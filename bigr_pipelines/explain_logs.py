# coding: utf-8

"""This script parses the last snakemake log available and search for rule statuses"""

import argparse
import rich_argparse
import os

from loguru import logger
from pandas import DataFrame
from pathlib import Path
from typing import Generator


def search_terms_in_log(path: Path) -> str:
    logger.debug(f"Searching rule status in {path=}")
    with path.open("r") as log_stream:
        for line in log_stream:
            if "oom" in line:
                return "OOM"
            if "TIMEOUT" in line:
                return "TIMEOUT"
            if "At least one job did not complete successfully." in line:
                return "Unknown error"
        return "Success"

def search_logs(path: Path) -> Generator[str, None, None]:
    logger.debug(f"Searching logs in {path=}")
    with path.open("r") as log_stream:
        for line in log_stream:
            if "slurm_logs" in line:
                log_path = [i for i in line[:-1].split(" ") if "/slurm_logs/" in i]
                for log in log_path:
                    log = Path(log)
                    if log.exists():
                        yield log

def get_last_log(path: Path) -> str:
    log_dir = path / ".snakemake" / "log"
    if not log_dir.exists():
        raise FileNotFoundError(f"{log_dir=} not found. No snakemake pipeline was run at {path=}")
    return sorted(log_dir.iterdir())[-1]

def get_rule_name_from_log_path(path: Path) -> str:
    tmp = str(path.parent.parent.name)
    if tmp == "slurm_logs":
        return str(path.parent.name)
    return tmp

def get_wildcards_from_log_path(path: Path) -> str:
    tmp = str(path.parent.parent.name)
    if tmp == "slurm_logs":
        return ""
    return str(path.parent.name)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=rich_argparse.ArgumentDefaultsRichHelpFormatter,
    )
    parser.add_argument(
        "-w", "--workdir",
        default=os.getcwd(),
        help="Path to snakemake working directory",
        type=str,
    )
    args = parser.parse_args()

    last_log = get_last_log(Path(args.workdir))
    log_files = list(search_logs(last_log))
    results = []
    for log_file in log_files:
        results.append({
            "rule_name": get_rule_name_from_log_path(log_file), 
            "wilcards": get_wildcards_from_log_path(log_file),
            "status": search_terms_in_log(log_file)
            })
    print(DataFrame.from_records(results).to_markdown())
