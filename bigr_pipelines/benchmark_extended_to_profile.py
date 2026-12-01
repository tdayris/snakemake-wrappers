# coding: utf-8

"""
Read snakemake extended benchamrk TSV files, merge them,
annotate them, and write reservation recommendations.
"""

import ast
import argparse
import collections
import dataclasses
import humanfriendly
import pandas
import pathlib
import psutil
import numpy
import rich_argparse
import shutil
import snakemake.utils
import subprocess
import sys

from loguru import logger
from snakemake.shell import shell


@dataclasses.dataclass
class MockSizeEstimate:
    size_mb: int


def fmt_bytes(bt: int) -> str:
    return humanfriendly.format_size(bt if not numpy.isnan(bt) else 0)


def fmt_mb(mb: int) -> str:
    return fmt_bytes(mb * 10**6)


def fmt_gb(gb: int) -> str:
    return fmt_mb(gb * 10**3)


def fmt_tb(tb: int) -> str:
    return fmt_gb(tb * 1_000)


def fmt_seconds(sec: int) -> str:
    return humanfriendly.format_timespan(sec if not numpy.isnan(sec) else 0)


def fmt_minutes(minutes: int) -> str:
    return fmt_seconds(minutes * 60)


def fmt_hours(hours: int) -> str:
    return fmt_minutes(hours * 60)


def fmt_days(days: int) -> str:
    return fmt_hours(days * 24)


def fmt_month(month: int) -> str:
    return fmt_days(month * 30)


def bytes_to_mb(b: int | float) -> int | float:
    return b / 10**6


def mb_to_gb(mb: int | float) -> int | float:
    return mb / 1_000


def bytes_to_gb(b: int | float) -> int | float:
    return mb_to_gb(bytes_to_mb(b))


def gb_to_mb(gb: int | float) -> int | float:
    return gb * 1_000


def tb_to_mb(tb: int | float) -> int | float:
    return tb * 10**6


def min_to_sec(minutes: int | float) -> int | float:
    return minutes * 60


def sec_to_min(sec: int | float) -> int | float:
    return sec / 60


def min_to_h(minutes: int | float) -> int | float:
    return minutes / 60


def sec_to_h(sec: int | float) -> int | float:
    return min_to_h(sec_to_min(sec))


def series_of_dicts_to_frame(
    series: pandas.Series,
    series_name: str,
) -> pandas.DataFrame:
    """Expand a pandas column with dict/json into a pandas DataFrame"""
    records: pandas.DataFrame = pandas.json_normalize(
        series.dropna().map(ast.literal_eval)
    )
    records.columns = [f"{series_name}_{c}" for c in records.columns]
    return records


def load_google_machine_types(
    machine_types_path: pathlib.Path,
    googlebatch_boot_disk_type: str = "hyperdisk-balanced",
) -> pandas.DataFrame:
    logger.info(f"Selecting Google machine types from {machine_types_path=}")
    # Thank you Nils Knieling !
    # https://gcloud-compute.com/europe-west9.html
    # Copy -> Paste -> to CSV
    # Loading machine types CSV
    machine_types = pandas.read_csv(machine_types_path)
    machine_types = machine_types[["Name", "vCPU", "Memory", "#", "Hour"]]

    # Filtering machines which cannot be used with batch or paris
    machine_types["vCPU"] = [int(str(i).split(" ")[0]) for i in machine_types.vCPU]
    machine_types = machine_types[machine_types["#"] == 3]
    allowed_machine_types_hyperdisk_balanced: tuple[str] = (
        "c3",
        "c3d",
        "c4",
        "c4a",
        "c4d",
        "n4",
        "n4a",
        "n4d",
        "h3",
        "m3",
        "g4",
        "a3",
        "a4",
    )
    allowed_machine_types_hyperdisk_extreme: tuple[str] = (
        "c3",
        "c3d",
        "c4",
        "n4",
        "m3",
    )
    allowed_machine_types_hyperdisk_balanced_nvidia: tuple[str] = ("n4", "n4a", "n4d")
    # Keep only machines that accept hyperdisks.
    if googlebatch_boot_disk_type == "hyperdisk-balanced":
        machine_types = machine_types[
            machine_types["Name"].str.startswith(
                allowed_machine_types_hyperdisk_balanced
            )
        ]
    elif googlebatch_boot_disk_type == "hyperdisk-extreme":
        machine_types = machine_types[
            machine_types["Name"].str.startswith(
                allowed_machine_types_hyperdisk_extreme
            )
        ]

    # Remove tailing white spaces on str cols
    machine_types = machine_types.apply(
        lambda col: col.str.strip() if col.dtype == "object" else col
    )

    # Sorting to always return cheapest mechine
    machine_types = machine_types.sort_values(by="Hour", ascending=True)
    return machine_types


def chose_google_machine_type(
    known: pandas.DataFrame,
    machine_types_path: pandas.DataFrame,
    googlebatch_boot_disk_type: str = "hyperdisk-balanced",
) -> str:
    """Chose the right machine type"""
    # Actually assessing best machine type
    machine_lists: list[str | None] = [None, None, None]
    price_lists: list[str | None] = [None, None, None]
    # Best case
    cpu = known["threads"].min()
    mem_gb = known["memory_gb"].min()
    for machine in machine_types.itertuples():
        if (cpu <= machine.vCPU) and (mem_gb <= machine.Memory):
            machine_lists[0] = machine.Name
            price_lists[0] = machine.Hour
            break

    # Mean case
    cpu = known["threads"].mean()
    mem_gb = known["memory_gb"].mean()
    for machine in machine_types.itertuples():
        if (cpu <= machine.vCPU) and (mem_gb <= machine.Memory):
            machine_lists[1] = machine.Name
            price_lists[1] = machine.Hour
            break

    # Worst case
    cpu = known["threads"].max()
    mem_gb = known["memory_gb"].max()
    for machine in machine_types.itertuples():
        if (cpu <= machine.vCPU) and (mem_gb <= machine.Memory):
            machine_lists[2] = machine.Name
            price_lists[2] = machine.Hour
            break

    return machine_lists, price_lists


def cat_dataframes(
    paths: list[str | pathlib.Path],
) -> pandas.DataFrame:
    logger.info("Loading and concatenating benchmark files")
    frames = [
        pandas.read_csv(path, sep="\t", index_col=None, header=0) for path in paths
    ]
    return pandas.concat(frames, ignore_index=True)


def process_extended_benchmark(
    data: pandas.DataFrame,
    machine_types: pandas.DataFrame,
) -> pandas.DataFrame:
    benchmark: pandas.DataFrame = data.copy()

    # Expand resources and evaluate efficiency
    resources: pandas.DataFrame = series_of_dicts_to_frame(
        series=benchmark.resources.copy(),
        series_name="resources",
    )
    benchmark = pandas.concat(
        [
            benchmark,
            resources,
            pandas.DataFrame(
                {
                    "memory_efficiency": benchmark["max_rss"]
                    / resources["resources_mem_mb"],
                    "time_efficiency": benchmark["s"]
                    / resources["resources_runtime"].map(min_to_sec),
                    "disk_efficiency": (benchmark["io_out"] + benchmark["io_in"])
                    / resources["resources_disk_mb"],
                }
            ),
        ],
        axis=1,
    )

    # Expand input data size and convert to human
    input_data_size: pandas.DataFrame = series_of_dicts_to_frame(
        series=benchmark.input_size_mb.copy(),
        series_name="input_size_mb",
    )
    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(
                {
                    "input_size_mb_total": input_data_size.sum(axis=1),
                    "input_size_gb_total": input_data_size.sum(axis=1).map(mb_to_gb),
                    "human_input_size_total": input_data_size.sum(axis=1).map(fmt_mb),
                }
            ),
        ],
        axis=1,
    )

    # Additional human conversions
    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(
                {
                    "seconds": benchmark["s"].copy(),
                    "human_runtime": benchmark["s"].map(fmt_seconds),
                    "human_ram": benchmark["max_rss"].map(fmt_mb),
                    "minutes": benchmark["s"].map(sec_to_min),
                    "hours": benchmark["s"].map(sec_to_h),
                    "memory_mb": benchmark["max_rss"].copy(),
                    "memory_gb": benchmark["max_rss"].map(mb_to_gb),
                    "disk_bytes": benchmark["io_in"] + benchmark["io_out"],
                }
            ),
        ],
        axis=1,
    )
    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(
                {
                    "disk_mb": benchmark["disk_bytes"].map(bytes_to_mb),
                    "disk_gb": benchmark["disk_bytes"].map(bytes_to_gb),
                    "human_disk": benchmark["disk_bytes"].map(fmt_bytes),
                }
            ),
        ],
        axis=1,
    )

    # Determine best/worst cases
    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(
                {
                    "max_ram_mb": benchmark.groupby("rule_name")["memory_mb"].transform(
                        "max"
                    ),
                    "min_ram_mb": benchmark.groupby("rule_name")["memory_mb"].transform(
                        "min"
                    ),
                    "max_ram_gb": benchmark.groupby("rule_name")["memory_gb"].transform(
                        "max"
                    ),
                    "min_ram_gb": benchmark.groupby("rule_name")["memory_gb"].transform(
                        "min"
                    ),
                    "max_time_minutes": benchmark.groupby("rule_name")[
                        "minutes"
                    ].transform("max"),
                    "min_time_minutes": benchmark.groupby("rule_name")[
                        "minutes"
                    ].transform("min"),
                    "max_time_seconds": benchmark.groupby("rule_name")[
                        "seconds"
                    ].transform("max"),
                    "min_time_seconds": benchmark.groupby("rule_name")[
                        "seconds"
                    ].transform("min"),
                    "max_disk_mb": benchmark.groupby("rule_name")["disk_mb"].transform(
                        "max"
                    ),
                    "min_disk_mb": benchmark.groupby("rule_name")["disk_mb"].transform(
                        "min"
                    ),
                    "max_disk_gb": benchmark.groupby("rule_name")["disk_gb"].transform(
                        "max"
                    ),
                    "min_disk_gb": benchmark.groupby("rule_name")["disk_gb"].transform(
                        "min"
                    ),
                    "max_input_size_mb": benchmark.groupby("rule_name")[
                        "input_size_mb_total"
                    ].transform("max"),
                    "min_input_size_mb": benchmark.groupby("rule_name")[
                        "input_size_mb_total"
                    ].transform("min"),
                }
            ),
        ],
        axis=1,
    )
    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(
                {
                    "human_max_ram": benchmark["max_ram_mb"].map(fmt_mb),
                    "human_min_ram": benchmark["min_ram_mb"].map(fmt_mb),
                    "human_max_time": benchmark["max_time_minutes"].map(fmt_minutes),
                    "human_min_time": benchmark["min_time_minutes"].map(fmt_minutes),
                    "human_max_disk": benchmark["max_disk_mb"].map(fmt_mb),
                    "human_min_disk": benchmark["min_disk_mb"].map(fmt_mb),
                }
            ),
        ],
        axis=1,
    )

    # Compute resources ratios
    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(
                {
                    "minutes_per_in_mb": [
                        minutes / input_size_mb if input_size_mb > 0 else 0
                        for minutes, input_size_mb in zip(
                            benchmark["max_time_minutes"],
                            benchmark["max_input_size_mb"],
                        )
                    ],
                    "seconds_per_in_mb": [
                        seconds / input_size_mb if input_size_mb > 0 else 0
                        for seconds, input_size_mb in zip(
                            benchmark["max_time_seconds"],
                            benchmark["max_input_size_mb"],
                        )
                    ],
                    "memory_mb_per_in_mb": [
                        memory_mb / input_size_mb if input_size_mb > 0 else 0
                        for memory_mb, input_size_mb in zip(
                            benchmark["max_ram_mb"], benchmark["max_input_size_mb"]
                        )
                    ],
                    "memory_gb_per_in_mb": [
                        memory_gb / input_size_mb if input_size_mb > 0 else 0
                        for memory_gb, input_size_mb in zip(
                            benchmark["max_ram_gb"], benchmark["max_input_size_mb"]
                        )
                    ],
                    "disk_mb_per_in_mb": [
                        disk_mb / input_size_mb if input_size_mb > 0 else 0
                        for disk_mb, input_size_mb in zip(
                            benchmark["max_disk_mb"], benchmark["max_input_size_mb"]
                        )
                    ],
                    "disk_gb_per_in_mb": [
                        disk_gb / input_size_mb if input_size_mb > 0 else 0
                        for disk_gb, input_size_mb in zip(
                            benchmark["max_disk_gb"], benchmark["max_input_size_mb"]
                        )
                    ],
                }
            ),
        ],
        axis=1,
    )

    # Determine anchors
    script_dir: pathlib.Path = pathlib.Path(__file__).resolve().parent
    remaining_disk_space_bytes: int = shutil.disk_usage(script_dir).free
    available_ram_bytes: int = psutil.virtual_memory().total

    # Determine prediction functions
    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(
                {
                    "prediction_function_ram_mb": [
                        (
                            f"attempt * {memory_mb_per_in_mb} * input.size_mb"
                            if memory_mb_per_in_mb <= 1
                            else f"attempt * {memory_mb}"
                        )
                        for memory_mb_per_in_mb, memory_mb in zip(
                            benchmark["memory_mb_per_in_mb"], benchmark["memory_mb"]
                        )
                    ],
                    "prediction_function_time_minutes": [
                        (
                            f"attempt * {minutes_per_in_mb} * input.size_mb"
                            if minutes_per_in_mb <= 1
                            else f"attempt * {minutes}"
                        )
                        for minutes, minutes_per_in_mb in zip(
                            benchmark["minutes"], benchmark["minutes_per_in_mb"]
                        )
                    ],
                    "prediction_function_time_seconds": [
                        (
                            f"attempt * {seconds_per_in_mb} * input.size_mb"
                            if seconds_per_in_mb <= 1
                            else f"attempt * {seconds}"
                        )
                        for seconds, seconds_per_in_mb in zip(
                            benchmark["seconds"], benchmark["seconds_per_in_mb"]
                        )
                    ],
                    "prediction_function_disk_mb": [
                        (
                            f"attempt * {disk_mb_per_in_mb} * input.size_mb"
                            if disk_mb_per_in_mb <= 1
                            else f"attempt * {disk_mb}"
                        )
                        for disk_mb, disk_mb_per_in_mb in zip(
                            benchmark["disk_mb"], benchmark["disk_mb_per_in_mb"]
                        )
                    ],
                    "prediction_function_disk_gb": [
                        (
                            f"attempt * {disk_gb_per_in_mb} * input.size_mb"
                            if disk_gb_per_in_mb <= 1
                            else f"attempt * {disk_gb}"
                        )
                        for disk_gb_per_in_mb, disk_gb in zip(
                            benchmark["disk_gb_per_in_mb"], benchmark["disk_gb"]
                        )
                    ],
                }
            ),
        ],
        axis=1,
    )

    per_scope_functions = collections.defaultdict(list)
    for job in benchmark.itertuples():
        # Google prediction functions
        max_ram: int = tb_to_mb(1)
        min_ram: int | float = max(job.min_ram_mb, gb_to_mb(1.7))
        per_scope_functions["googlebatch_memory"].append(
            f"round(min({max_ram}, max({min_ram}, {job.prediction_function_ram_mb})))"
        )

        min_disk: int = max(job.min_disk_gb, 35)
        per_scope_functions["googlebatch_boot_disk_gb"].append(
            f"round(min(1000, max({min_disk}, {job.prediction_function_disk_gb})))"
        )

        one_month: int = 2.6298 * 10**6
        ten_minutes: int = max(min_to_sec(10), job.min_time_seconds)
        per_scope_functions["googlebatch_max_run_duration"].append(
            f"round(min({one_month}, max({ten_minutes}, {job.prediction_function_time_seconds})))"
        )

        machine, price = chose_google_machine_type(
            benchmark[benchmark["rule_name"] == job.rule_name], machine_types
        )
        per_scope_functions["googlebatch_machine_type_best"].append(machine[0])
        per_scope_functions["googlebatch_machine_type_worst"].append(machine[-1])
        per_scope_functions["googlebatch_machine_price_best"].append(price[0])
        per_scope_functions["googlebatch_machine_price_worst"].append(price[-1])

        # Slurm / local prediction functions
        ten_minutes: int = max(10, job.min_time_seconds)
        per_scope_functions["slurm_runtime"].append(
            f"round(min({one_month}, max({ten_minutes}, {job.prediction_function_time_minutes})))"
        )

        max_ram = 760_000
        min_ram = 250
        per_scope_functions["slurm_mem"].append(
            f"round(min({max_ram}, max({min_ram}, {job.prediction_function_ram_mb})))"
        )
        per_scope_functions["slurm_mem_mb"].append(per_scope_functions["slurm_mem"][-1])

        per_scope_functions["slurm_disk_mb"].append(
            f"round(min({remaining_disk_space_bytes}, max(1, {job.prediction_function_disk_mb})))"
        )
        per_scope_functions["slurm_account_cmd"].append(
            "sacctmgr -nP show assoc where user=$USER format=account"
        )

        per_scope_functions["slurm_account"].append("igr_hpc")
        per_scope_functions["cluster_cmd"].append(
            "scontrol show config | grep ClusterName"
        )
        per_scope_functions["cluster"].append("flamingo")

    benchmark = pandas.concat(
        [
            benchmark,
            pandas.DataFrame(per_scope_functions),
        ],
        axis=1,
    )

    # Build example predictions
    for attempt in (1, 2, 13):
        for resource in (
            "googlebatch_memory",
            "googlebatch_boot_disk_gb",
            "googlebatch_max_run_duration",
            "slurm_runtime",
            "slurm_mem",
            "slurm_disk_mb",
        ):
            prediction = [].copy()
            efficiency = [].copy()
            human = [].copy()
            for job in benchmark.itertuples():
                input = MockSizeEstimate(size_mb=job.input_size_mb_total)
                prediction.append(eval(getattr(job, resource)))
                if resource in ("googlebatch_memory", "slurm_mem"):
                    efficiency.append(prediction[-1] / job.memory_mb)
                    human.append(fmt_mb(prediction[-1]))
                elif resource == "slurm_runtime":
                    efficiency.append(prediction[-1] / job.minutes)
                    human.append(fmt_minutes(prediction[-1]))
                elif resource == "googlebatch_max_run_duration":
                    efficiency.append(prediction[-1] / job.seconds)
                    human.append(fmt_seconds(prediction[-1]))
                elif resource == "slurm_disk_mb":
                    efficiency.append(prediction[-1] / job.disk_mb)
                    human.append(fmt_mb(prediction[-1]))
                else:
                    efficiency.append(prediction[-1] / job.disk_gb)
                    human.append(fmt_gb(prediction[-1]))

            benchmark = pandas.concat(
                [
                    benchmark,
                    pandas.DataFrame(
                        {
                            f"example_prediction_function_{resource}_attempt_{attempt}": prediction.copy(),
                            f"efficiency_prediction_function_{resource}_attempt_{attempt}": efficiency.copy(),
                            f"human_example_prediction_function_{resource}_attempt_{attempt}": human.copy(),
                        }
                    ),
                ],
                axis=1,
            )

    benchmark = benchmark.sort_values(by=["rule_name", "input_size_mb_total"])
    return benchmark


def save_results(
    directory: pathlib.Path,
    benchmark: pandas.DataFrame,
    cluster_name: str = "",
    slurm_account: str = "",
    seed: int = 42,
) -> None:
    benchmark_path: pathlib.Path = directory / "benchmarks.csv"
    logger.info(f"Saving benchmarks to {benchmark_path}")
    benchmark_path.parent.mkdir(parents=True, exist_ok=True)
    benchmark.to_csv(benchmark_path, sep=",", header=True, index=False)

    # Save google profile
    google_config = directory / "gcloud" / "config.yaml"
    google_config.parent.mkdir(parents=True, exist_ok=True)
    google_config_content = ["set-resources:"]
    for rule in sorted(set(benchmark.rule_name)):
        subset: pandas.DataFrame = benchmark[benchmark["rule_name"] == rule]
        nb_observations: int = len(subset)
        is_enough: str = (
            ", which is not enough to be reliable" if nb_observations <= 30 else "."
        )
        rule_info = next(subset.sample(n=1, random_state=seed).itertuples(index=False))
        google_config_content += [
            f"  {rule}:",
            f"    # Threads: {rule_info.threads}",
            f"    # Statistics made on {nb_observations} observation(s){is_enough}",
            "",
            "    # RAM reservation",
            "    # Remember we need at least ~500Mo for python + Snakemake + Apptainer, ~500Mo for OS",
            f"    # RAM required by this rule: {rule_info.human_min_ram} -> {rule_info.human_max_ram}",
            f"    # The prediction function below has an efficiency of {rule_info.efficiency_prediction_function_googlebatch_memory_attempt_1 * 100:.2f}% on first attempt",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 1st attempt: {rule_info.human_example_prediction_function_googlebatch_memory_attempt_1}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 2nd attempt: {rule_info.human_example_prediction_function_googlebatch_memory_attempt_2}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 13th attempt: {rule_info.human_example_prediction_function_googlebatch_memory_attempt_13}",
            f"    googlebatch_memory: {rule_info.googlebatch_memory}",
            "",
            "    # Time reservation",
            f"    # Time required by this rule: {rule_info.human_min_time} -> {rule_info.human_max_time}",
            f"    # The prediction function below has an efficiency of {rule_info.efficiency_prediction_function_googlebatch_max_run_duration_attempt_1 * 100:.2f}% on first attempt",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 1st attempt: {rule_info.human_example_prediction_function_googlebatch_max_run_duration_attempt_1}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 2nd attempt: {rule_info.human_example_prediction_function_googlebatch_max_run_duration_attempt_2}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 13th attempt: {rule_info.human_example_prediction_function_googlebatch_max_run_duration_attempt_13}",
            f"    googlebatch_max_run_duration: {rule_info.googlebatch_max_run_duration}",
            "",
            "    # Disk size reservation",
            "    # Remember, Google Cloud Batch API requires a minimum of 35Gb disk space",
            f"    # Disk space required by this rule: {rule_info.human_min_disk} -> {rule_info.human_max_disk}",
            f"    # The prediction function below has an efficiency of {rule_info.efficiency_prediction_function_googlebatch_boot_disk_gb_attempt_1 * 100:.2f}% on first attempt",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 1st attempt: {rule_info.human_example_prediction_function_googlebatch_boot_disk_gb_attempt_1}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 2nd attempt: {rule_info.human_example_prediction_function_googlebatch_boot_disk_gb_attempt_2}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 13th attempt: {rule_info.human_example_prediction_function_googlebatch_boot_disk_gb_attempt_13}",
            f"    googlebatch_boot_disk_gb: {rule_info.googlebatch_boot_disk_gb}",
            "",
            "    # Machine type reservation",
            "    # Remember most of the machine types are not available on Google Batch API, only available ones are selcted below",
            f"    # Machine required in best case: {rule_info.googlebatch_machine_type_best} ({rule_info.googlebatch_machine_price_best} $ per hour)",
            f"    # In best case, this rule would cost up to {rule_info.googlebatch_machine_price_best * rule_info.hours}$",
            f"    # Machine required in worst case: {rule_info.googlebatch_machine_type_worst} ({rule_info.googlebatch_machine_price_worst} $ per hour)",
            f"    # In worst case, this rule would cost up to {rule_info.googlebatch_machine_price_worst * rule_info.hours}$",
            f"    googlebatch_machine_type: '{rule_info.googlebatch_machine_type_best}'",
            "",
        ]
    with google_config.open("w") as yaml_stream:
        yaml_stream.write("\n".join(google_config_content))

    # Save google information in markdown
    google_markdown: pathlib.Path = directory / "gcloud" / "README.md"
    google_markdown_content = [
        "# Reservation advices on Google-cloud, using Batch-api",
        "",
        f"This document has been published on {date}. All prices and machine availability is relative to that date.",
        "",
    ]
    for rule in sorted(set(benchmark.clean_rule_name)):
        subset: pandas.DataFrame = benchmark[
            benchmark["clean_rule_name"] == rule
        ].copy()
        nb_observations: int = len(subset)
        is_enough: str = (
            ", which is not enough to be reliable" if nb_observations <= 30 else "."
        )
        rule_info = next(subset.sample(n=1, random_state=seed).itertuples(index=False))
        resources_plot: pathlib.Path = directory / "gcloud" / f"{rule}_resources.png"
        save_resources_graph(benchmark=subset, output=resources_plot)
        subset = subset[["max_rss", "s", "disk_gb"]]
        subset.columns = ["RAM_in_Mb", "Runtime_in_seconds", "Disk_size_in_Gb"]
        google_markdown_content += [
            f"## {rule}",
            "",
            f" Tests performed on {nb_observations} datasets{is_enough}",
            "",
            f"![{rule}_resources]({resources_plot.resolve()})",
            "",
            f"This rule requires between {rule_info.human_min_ram} and {rule_info.human_max_ram} to run, remember that this does not include the weight on Snakemake and Linux VM.",
            "",
            f"This rule takes between {rule_info.human_min_time} and {rule_info.human_max_time} to run, remember that this does not include VM deployment.",
            "",
            f"This rule uses between {rule_info.human_min_disk} and {rule_info.human_max_disk} to run, remember that this does not include VM and containers size.",
            "",
            "Reservations through google batch works in Mb of RAM, seconds, and Gb of disk space.",
            "",
            f"{subset.describe().to_markdown()}" "",
        ]

    # Save flamingo profile
    slurm_config = directory / "slurm" / "config.yaml"
    slurm_config.parent.mkdir(parents=True, exist_ok=True)
    flamingo_config_content = ["set-resources:"]
    for rule in sorted(set(benchmark.rule_name)):
        subset: pandas.DataFrame = benchmark[benchmark["rule_name"] == rule]
        nb_observations: int = len(subset)
        is_enough: str = (
            ", which is not enough to be reliable" if nb_observations <= 30 else "."
        )
        rule_info = next(subset.sample(n=1, random_state=seed).itertuples(index=False))
        flamingo_config_content += [
            f"  {rule}:",
            f"    # Threads: {rule_info.threads}",
            f"    # Statistics made on {nb_observations} observation(s){is_enough}",
            "",
            "    # RAM reservation",
            f"    # RAM required by this rule: {rule_info.human_min_ram} -> {rule_info.human_max_ram}",
            f"    # The prediction function below has an efficiency of {rule_info.efficiency_prediction_function_slurm_mem_attempt_1 * 100:.2f}% on first attempt",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 1st attempt: {rule_info.human_example_prediction_function_slurm_mem_attempt_1}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 2nd attempt: {rule_info.human_example_prediction_function_slurm_mem_attempt_2}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 13th attempt: {rule_info.human_example_prediction_function_slurm_mem_attempt_13}",
            f"    mem: {rule_info.slurm_mem}",
            "",
            "    # Time reservation",
            f"    # Time required by this rule: {rule_info.human_min_time} -> {rule_info.human_max_time}",
            f"    # The prediction function below has an efficiency of {rule_info.efficiency_prediction_function_slurm_runtime_attempt_1 * 100:.2f}% on first attempt",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 1st attempt: {rule_info.human_example_prediction_function_slurm_runtime_attempt_1}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 2nd attempt: {rule_info.human_example_prediction_function_slurm_runtime_attempt_2}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 13th attempt: {rule_info.human_example_prediction_function_slurm_runtime_attempt_13}",
            f"    runtime: {rule_info.slurm_runtime}",
            "",
            "    # Disk size reservation",
            "    # Remember, Google Cloud Batch API requires a minimum of 35Gb disk space",
            f"    # Disk space required by this rule: {rule_info.human_min_disk} -> {rule_info.human_max_disk}",
            f"    # The prediction function below has an efficiency of {rule_info.efficiency_prediction_function_slurm_disk_mb_attempt_1 * 100:.2f}% on first attempt",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 1st attempt: {rule_info.human_example_prediction_function_slurm_disk_mb_attempt_1}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 2nd attempt: {rule_info.human_example_prediction_function_slurm_disk_mb_attempt_2}",
            f"    # Example reservation for a dataset of {rule_info.human_input_size_total} of input, 13th attempt: {rule_info.human_example_prediction_function_slurm_disk_mb_attempt_13}",
            f"    disk_mb: {rule_info.slurm_disk_mb}",
            "",
        ]

        if slurm_account != "":
            flamingo_config_content += [
                "    # Account",
                f"    # Command line used to get account: `{rule_info.slurm_account_cmd}`",
                f"    slurm_account: '{rule_info.slurm_account}'",
                "",
            ]

        if cluster_name != "":
            flamingo_config_content += [
                "    # Cluster",
                f"    # Command line used to get cluster name: `{rule_info.cluster_cmd}`",
                f"    cluster: '{rule_info.cluster}'",
            ]

    with slurm_config.open("w") as yaml_stream:
        yaml_stream.write("\n".join(flamingo_config_content))

    # Save google information in markdown
    google_markdown: pathlib.Path = directory / "slurm" / "README.md"
    google_markdown_content = [
        "# Reservation advices on slurm computing cluster",
        "",
        f"This document has been published on {date}.",
        "",
    ]
    for rule in sorted(set(benchmark.clean_rule_name)):
        subset: pandas.DataFrame = benchmark[
            benchmark["clean_rule_name"] == rule
        ].copy()
        nb_observations: int = len(subset)
        is_enough: str = (
            ", which is not enough to be reliable" if nb_observations <= 30 else "."
        )
        rule_info = next(subset.sample(n=1, random_state=seed).itertuples(index=False))
        resources_plot: pathlib.Path = directory / "slurm" / f"{rule}_resources.png"
        save_resources_graph(benchmark=subset, output=resources_plot)
        subset = subset[["max_rss", "minutes", "disk_mb"]]
        subset.columns = ["RAM_in_Mb", "Runtime_in_minutes", "Disk_size_in_Mb"]
        google_markdown_content += [
            f"## {rule}",
            "",
            f" Tests performed on {nb_observations} datasets{is_enough}",
            "",
            f"![{rule}_resources]({resources_plot.resolve()})",
            "",
            f"This rule requires between {rule_info.human_min_ram} and {rule_info.human_max_ram} to run, remember that this does not include the weight on Snakemake and Linux VM.",
            "",
            f"This rule takes between {rule_info.human_min_time} and {rule_info.human_max_time} to run, remember that this does not include VM deployment.",
            "",
            f"This rule uses between {rule_info.human_min_disk} and {rule_info.human_max_disk} to run, remember that this does not include VM and containers size.",
            "",
            "Reservations through google batch works in Mb of RAM, seconds, and Gb of disk space.",
            "",
            f"{subset.describe().to_markdown()}" "",
        ]


def setup_logging(
    verbosity: int,
) -> None:
    """set-up logging levels"""
    logger.remove()
    if verbosity >= 2:
        level = "DEBUG"
    elif verbosity == 1:
        level = "INFO"
    else:
        level = "WARNING"
    logger.add(
        sys.stderr, level=level, format="{time:DD-MM-YY:HH:mm:ss} | {level} | {message}"
    )


def find_tsv(
    benchmark_dir: str | pathlib.Path,
) -> typing.Generator[pathlib.Path, None, None]:
    if isinstance(benchmark_dir, str):
        benchmark_dir = pathlib.Path(benchmark_dir)
    logger.debug(f"Looking for benchmarks in {str(benchmark_dir.resolve())}")

    for content in benchmark_dir.iterdir():
        if content.is_dir():
            yield from find_tsv(content)
        else:
            with content.open("r") as content_stream:
                first_line = content_stream.readline()
                if first_line.startswith("s\th:m:s\t"):
                    yield content


if __name__ == "__main__":
    paris_machine_types = pathlib.Path(__file__).parent / "paris_machine_types.csv"
    cluster_name: str = ""
    slurm_account: str = ""
    try:
        cluster_name = shell(
            cmd="scontrol show config | grep ClusterName | rev | cut -f 1 -d ' ' | rev",
            read=True,
        ).strip()
    except subprocess.CalledProcessError:
        logger.warning(
            "Could not determine cluster name, "
            "switching off this parameter in slurm profile"
        )

    try:
        slurm_account = shell(
            cmd="sacctmgr -nP show assoc where user=$USER format=account", read=True
        ).strip()
    except subprocess.CalledProcessError:
        logger.warning(
            "Could not determine cluster account, "
            "switching off this parameter in slurm profile"
        )

    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=rich_argparse.ArgumentDefaultsRichHelpFormatter,
    )

    parser.add_argument(
        "-b",
        "--benchmark-directory",
        help="Path to benchmark directory",
        default="benchmarks",
        type=str,
    )
    parser.add_argument(
        "-o",
        "--output-directory",
        help="Path to outptu directory, where profiles and tables are saved",
        default="workflow-profile-auto",
        type=str,
    )
    parser.add_argument(
        "-m",
        "--google-machines",
        help="Path to a CSV file that lists google machines",
        default=str(paris_machine_types.resolve()),
        type=str,
    )
    parser.add_argument(
        "--rule-name-replacement",
        help="Optional path to a csv file used to replace rule names",
        default="None",
        type=str,
    )
    parser.add_argument(
        "--slurm-account",
        help="The slurm account",
        type=str,
        default=slurm_account,
    )
    parser.add_argument(
        "--cluster-name",
        help="The name of the cluster (if any)",
        type=str,
        default=cluster_name,
    )
    parser.add_argument(
        "--seed",
        help="Set random state for examples",
        default=42,
        type=int,
    )
    parser.add_argument(
        "-v",
        "--verbose",
        help="Increase verbosity (use -v for INFO, -vv for DEBUG).",
        action="count",
        default=0,
    )
    args = parser.parse_args()
    setup_logging(args.verbose)

    tsv_paths: Generator[pathlib.Path, None, None] = list(
        find_tsv(args.benchmark_directory)
    )
    data: pandas.DataFrame = cat_dataframes(tsv_paths)

    machine_types: pandas.DataFrame = load_google_machine_types(
        pathlib.Path(args.google_machines)
    )

    benchmarks: pandas.DataFrame = process_extended_benchmark(data, machine_types)
    save_results(
        directory=pathlib.Path(args.output_directory),
        benchmark=benchmarks,
        slurm_account=args.slurm_account,
        cluster_name=args.cluster_name,
        seed=args.seed,
    )
