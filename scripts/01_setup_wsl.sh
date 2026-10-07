#!/usr/bin/env bash
# HerediScan - Week 1, step 1: set up the Linux side.
# Run inside WSL Ubuntu as your normal user (not root):
#     bash /mnt/c/HerediScan/code/scripts/01_setup_wsl.sh
# Project files live in C:\HerediScan (seen from Ubuntu as /mnt/c/HerediScan).
# Software (Miniforge/conda) installs inside Ubuntu, in ~/miniforge3.
# Safe to re-run: finished steps are skipped.
set -euo pipefail

PROJECT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"   # /mnt/c/HerediScan
REPO="$PROJECT/code"
LOGS="$PROJECT/logs"
TODAY="$(date +%F)"
mkdir -p "$LOGS"
exec > >(tee -a "$LOGS/setup_${TODAY}.log") 2>&1
echo "=== HerediScan setup started $(date -Is); project folder: $PROJECT"

# 0. Docker Desktop must already be running with WSL integration on
if ! docker info >/dev/null 2>&1; then
  echo "ERROR: Docker is not reachable from WSL."
  echo "Open Docker Desktop > Settings > Resources > WSL integration, enable Ubuntu, then re-run."
  exit 1
fi

echo "=== 1. System packages"
sudo apt-get update -y
sudo apt-get install -y git wget curl unzip ca-certificates build-essential

echo "=== 2. Miniforge (conda)"
if [ ! -d "$HOME/miniforge3" ]; then
  wget -q -O /tmp/miniforge.sh \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
  bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"
  "$HOME/miniforge3/bin/conda" init bash
fi
# shellcheck disable=SC1091
source "$HOME/miniforge3/etc/profile.d/conda.sh"

echo "=== 3. Conda environment 'herediscan'"
if conda env list | grep -E '^herediscan\s' >/dev/null; then
  conda env update -n herediscan -f "$REPO/environment.yml"
else
  conda env create -f "$REPO/environment.yml"
fi
conda activate herediscan

echo "=== 4. Smoke tests"
docker run --rm hello-world
( cd /tmp && nextflow run hello -ansi-log false )

echo "=== 5. Record tool versions"
VERS="$LOGS/tool_versions_${TODAY}.txt"
{
  echo "recorded: $(date -Is)"
  echo "os: $(grep PRETTY_NAME /etc/os-release | cut -d= -f2 | tr -d '\"')"
  echo "wsl kernel: $(uname -r)"
  echo "docker: $(docker --version)"
  echo "conda: $(conda --version)"
  echo "nextflow: $(nextflow -version 2>&1 | grep -i 'version' | head -n1 | xargs)"
  echo "java: $(java -version 2>&1 | head -n1)"
  echo "python: $(python --version 2>&1)"
  echo "samtools: $(samtools --version | head -n1)"
  echo "bcftools: $(bcftools --version | head -n1)"
  echo "htslib/tabix: $(tabix --version | head -n1)"
  echo "bedtools: $(bedtools --version)"
  echo "git: $(git --version)"
} | tee "$VERS"
conda env export -n herediscan --no-builds > "$LOGS/conda_env_${TODAY}.yml"

echo "=== 6. Git repository"
cd "$REPO"
if [ ! -d .git ]; then
  git init -b main
fi
# Windows drive: ignore file-permission noise and keep Linux line endings
git config core.fileMode false
git config core.autocrlf false
if [ -z "$(git config user.name || true)" ]; then
  echo "NOTE: set your git identity, then commit:"
  echo '  git config --global user.name "Pranshu Jivnani"'
  echo '  git config --global user.email "<your GitHub email>"'
else
  git add -A
  git commit -m "Week 1: project skeleton, environment and setup scripts" || true
fi

echo "=== Setup finished $(date -Is). Versions saved to $VERS"
