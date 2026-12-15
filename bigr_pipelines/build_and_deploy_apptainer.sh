#!/usr/bin/bash
set -euo 'pipefail'
shopt -s 'nullglob'

build_docker_images() {
    echo -e "\nDOCKER\n"
    echo "Login if needed:"
    echo "docker login ghcr.io -u tdayris"

    echo "Build docker image from dockerfile ${VERSION}-${MODE}"
    docker build --build-arg MODE="${MODE}" --debug --progress 'plain' \
        -t snakemake-conda-apptainer:${VERSION}-${MODE} .
    echo "Define release tag"
    docker tag snakemake-conda-apptainer:${VERSION}-${MODE} \
        ghcr.io/tdayris/snakemake-conda-apptainer:${VERSION}-${MODE}
}

build_pipeline_image() {
    local PIPELINE_NAME="${1}"
    echo -e "\n${PIPELINE_NAME}\n"
    echo "Building conda environments for ${PIPELINE_NAME}"
    snakemake --profile "${PWD}/profiles/${MODE}" \
        --snakefile "${PWD}/${PIPELINE_NAME}/Snakefile" \
        --configfile "${PWD}/${PIPELINE_NAME}/config/config.yaml" \
        --conda-create-envs-only
    echo "Building apptainer definition file"
    snakemake --profile "${PWD}/profiles/${MODE}" \
        --snakefile "${PWD}/${PIPELINE_NAME}/Snakefile" \
        --configfile "${PWD}/${PIPELINE_NAME}/config/config.yaml" \
        --containerize "apptainer" > "${PIPELINE_NAME}.${VERSION}.${MODE}.definition"
    echo "Converting docker image to apptainer image format"
    apptainer build --force "snakemake-conda-apptainer:${VERSION}-${MODE}.sif" \
        "docker-daemon://snakemake-conda-apptainer:${VERSION}-${MODE}"
    echo "Updating definition file"
    sed -i 's|environment.yaml|environment.linux-64.pin.txt|g' \
        "${PIPELINE_NAME}.${VERSION}.${MODE}.definition"
    sed -i "s|From:.*|From: bigr_pipelines/snakemake-conda-apptainer:${VERSION}-${MODE}.sif|g" \
        "${PIPELINE_NAME}.${VERSION}.${MODE}.definition"
    sed -i 's|Bootstrap:.*|Bootstrap: localimage|g' \
        "${PIPELINE_NAME}.${VERSION}.${MODE}.definition"
    sed -i 's|\.\./||g' "${PIPELINE_NAME}.${VERSION}.${MODE}.definition"
    echo "Building apptainer image file"
    cd ../ && 
        apptainer build --disable-cache --force \
        "bigr_pipelines/${PIPELINE_NAME}.${VERSION}.${MODE}.sif" \
        "bigr_pipelines/${PIPELINE_NAME}.${VERSION}.${MODE}.definition" &&
        cd -
}


usage() {
    cat <<EOF
Usage $(basename "${0}") [OPTIONS]

Options:
  -u, --update-conda-envs   Use snakedeploy to update conda envs
  -p, --pin-conda-envs      Use snakedeploy to pin conda envs 
  -c, --clear-docker-cache  Clean docker cache to make space
  -t, --test-docker-image   Run the docker image with 'snakemake --help'
  --push-docker-image       Push built image to github
  --clear-docker-images     Remove all docker image locally
  --docker-login            Run docker login before any docker command
  --build-genome-download   Build genome-download image as well
  --build-mapping-dorado    Build mapping-dorado image as well
  -v, --version             Image version (default: 0.17)
  -m, --mode                Mode is one of: local, google, slurm (default: local)
  -h, --help                Show this message and exit
EOF
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

VERSION="0.17"
MODE="local"
DOCKER_LOGIN=false
UPDATE_CONDA_ENVS=false
PIN_CONDA_ENVS=false
CLEAR_DOCKER_CACHE=false
CLEAR_DOCKER_IMAGES=false
PUSH_DOCKER_IMAGE=false
TEST_DOCKER_IMAGE=false
BUILD_GENOME_DOWNLOAD=false
BUILD_MAPPING_DORADO=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        -u|--update-conda-envs)
            UPDATE_CONDA_ENVS=true
            shift
            ;;
        -p|--pin-conda-envs)
            PIN_CONDA_ENVS=true
            shift
            ;;
        -c|--clear-docker-cache)
            CLEAR_DOCKER_CACHE=true
            shift
            ;;
        -t|--test-docker-image)
            TEST_DOCKER_IMAGE=true
            shift
            ;;
        --push-docker-image)
            PUSH_DOCKER_IMAGE=true
            shift
            ;;
        --clear-docker-images)
            CLEAR_DOCKER_CACHE=true
            shift
            ;;
        --docker-login)
            DOCKER_LOGIN=true
            shift
            ;;
        --build-genome-download)
            BUILD_GENOME_DOWNLOAD=true
            shift
            ;;
        --build-mapping-dorado)
            BUILD_MAPPING_DORADO=true
            shift
            ;;
        -m|--mode)
            [[ $# -lt 2 ]] && die "--mode requires a value (local, batch, slurm)"
            MODE="${2}"
            shift 2
            ;;
        --mode=*)
            MODE="${1#*=}"
            shift
            ;;
        -v|--version)
            [[ $# -lt 2 ]] && die "--version requires a value"
            VERSION="${2}"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --)
            shift
            ARGS+=("$@")
            break
            ;;
        -*)
            die "Unknown option: $1 (see --help)"
            ;;
        *)
            die "Unknown option: $1 (see --help)"
            ;;
    esac
done

if [[ "${DOCKER_LOGIN}" == true ]]; then
    docker login
    docker login ghcr.io -u tdayris
fi

case "$MODE" in
    local|google|slurm)
        ;;
    *)
        die "Invalid mode '$MODE'. Must be one of: local, google, slurm"
        ;;
esac

if [[ "${CLEAR_DOCKER_CACHE}" == true ]]; then
    echo "INFO cleaning docker cache"
    docker builder prune --all #--force
else
    echo "Skipping docker cache clean"
fi

if [[ "${CLEAR_DOCKER_IMAGES}" == true ]]; then
    echo "INFO cleaning docker images"
    docker image prune -a
else
    echo "Skipping docker image clean"
fi

if [[ "${UPDATE_CONDA_ENVS}" == true ]]; then
    echo "INFO: Updating conda env for ${MODE}"
    snakedeploy update-conda-envs "environment_${MODE}.yaml"
else
    echo "Skipping environment updates"
fi

if [[ "${PIN_CONDA_ENVS}" == true ]]; then
    echo "INFO: Pinning conda env for ${MODE}"
    rm -v "environment_${MODE}.linux-64.pin.txt"
    snakedeploy pin-conda-envs "environment_${MODE}.yaml"
else
    echo "Skipping environment pinning"
fi

build_docker_images "${MODE}"

if [[ "${PUSH_DOCKER_IMAGE}" == true ]]; then
    echo "INFO: Push ${MODE} image to github"
    docker push "ghcr.io/tdayris/snakemake-conda-apptainer:${VERSION}-${MODE}"
else
    echo "Skipping docker registry push"
fi

if [[ "${TEST_DOCKER_IMAGE}" == true ]]; then
    echo "INFO: Testing docker image"
    docker run -it "snakemake-conda-apptainer:${VERSION}-${MODE}" snakemake --help
else
    echo "Skipping docker tests"
fi

if [[ "${BUILD_GENOME_DOWNLOAD}" == true ]]; then
    build_pipeline_image "genomes_download"
else
    echo "Skipping pipeline image build for genomes_download"
fi

if [[ "${BUILD_MAPPING_DORADO}" == true ]]; then
    build_pipeline_image "mapping_dorado"
else
    echo "Skipping pipeline image build for mapping_dorado"
fi

echo "INFO: Process over."
