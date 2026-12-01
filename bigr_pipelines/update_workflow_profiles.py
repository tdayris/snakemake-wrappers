# coding: utf-8

import os
import pathlib
import re
import snakemake.utils

from loguru import logger

def concatenate_yamls(yamls: list[pathlib.Path | None]) -> str:
    logger.debug(f"Concatenating {yamls=}")
    merged: list[str] = ["set-resources:"]
    for yml in yamls:
        if yml.exists():
            with yml.open("r") as yml_stream:
                merged.append(re.sub(r'^[^\n]*\n', '', "".join(yml_stream.readlines()), count=1))
    return "\n".join(merged)

def find_meta_wrapper(
    basedir: str,
    name: str,
) -> pathlib.Path:
    logger.debug(f"Searching {name=} in {basedir=}")
    meta_path: pathlib.Path = pathlib.Path(f"{basedir}/meta/bio/{name}")
    if not meta_path.exists():
        logger.error(f"Could not find {meta_path=}")
    return meta_path

def find_resources_config(
    meta: pathlib.Path, 
    profile: str,
)-> pathlib.Path:
    logger.debug(f"Looking for {profile=} within {meta=}")
    config: pathlib.Path = meta / "resources" / "workflow-profiles" / profile / "config.yaml"
    if not config.exists():
        logger.error(f"Could not find {config=}")
    return config

def save_new_profile(
    basedir: str,
    pipeline: str,
    meta_wrappers: list[str],
    profile: str,
) -> None:
    pipeline_dir: pathlib.Path = pathlib.Path(f"{basedir}/bigr_pipelines/{pipeline}")
    profile_dir: pathlib.Path = pipeline_dir / "workflow-profiles" / profile
    config_file = profile_dir / "config.yaml"
    snakemake.utils.makedirs(str(profile_dir.resolve()))
    logger.debug(f"Profile directory created at {profile_dir=}")
    meta_wrapper_dirs: list[pathlib.Path] = [
        find_meta_wrapper(basedir=basedir, name=w) for w in meta_wrappers
    ]
    meta_wrapper_resources: list[pathlib.Path] = [
        find_resources_config(meta=w, profile=profile) for w in meta_wrapper_dirs
    ]
    resources: str = concatenate_yamls(meta_wrapper_resources)
    logger.debug(f"Saving configuration at {config_file=}")
    with config_file.open("w") as config_stream:
        config_stream.write(resources)

if __name__ == "__main__":
    basedir: pathlib.Path = pathlib.Path(f"{os.getcwd()}/..").resolve()
    profiles: tuple[str] = ("slurm", "gcloud")
    pipelines: dict[str, list[str | pathlib.Path]] = {
        "genomes_download": ["genome_statistics", "download_genome_sequences", "download_genome_annotation"],
        "mapping_dorado": ["download_genome_sequences", "mapping_dorado", "single_fast5_to_pod5"],
    }
    for profile in profiles:
        for pipeline, meta_wrappers in pipelines.items():
            save_new_profile(
                basedir=basedir,
                pipeline=pipeline,
                meta_wrappers=meta_wrappers,
                profile=profile,
            )

