#!/usr/bin/env bash
# Read-only inputs. Activate a separate environment; preserve every rMATS output.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ANALYSIS_DIR="${ANALYSIS_DIR:-$(dirname -- "$SCRIPT_DIR")}"
# This optional file is local-only and is not distributed in repository_ready.
if [[ -f "$ANALYSIS_DIR/config/local_paths.env" ]]; then source "$ANALYSIS_DIR/config/local_paths.env"; fi
BAM_DIR="${BAM_DIR:-/path/to/bams}"
GTF="${GTF:-/path/to/Homo_sapiens.GRCh38.109.gtf}"
OUTPUT_DIR="${OUTPUT_DIR:-$ANALYSIS_DIR/rmats_output}"
TMP_DIR="${TMP_DIR:-$ANALYSIS_DIR/rmats_tmp}"
CONFIG_DIR="${CONFIG_DIR:-$ANALYSIS_DIR/config}"
METADATA_DIR="${METADATA_DIR:-$ANALYSIS_DIR/metadata}"
SUMMARY_DIR="${SUMMARY_DIR:-$ANALYSIS_DIR/results_summary}"
LOG_DIR="${LOG_DIR:-$ANALYSIS_DIR/logs}"
CONDA_BASE="${CONDA_BASE:-$HOME/miniforge3}"
CONDA_ENV=rmats_analysis
B1_FILE="$CONFIG_DIR/b1_ADHD.txt"
B2_FILE="$CONFIG_DIR/b2_HDFn.txt"
mkdir -p "$METADATA_DIR" "$LOG_DIR" "$SUMMARY_DIR"
exec 9>"$METADATA_DIR/run.lock"
flock -n 9 || { echo 'Another runner holds the analysis lock.' >&2; exit 1; }
if [[ -f "$METADATA_DIR/analysis_complete.json" || -f "$METADATA_DIR/rmats_completed.txt" ]]; then
  echo 'Refusing to overwrite a completed run. Use a new analysis directory only after explicit rerun approval.' >&2; exit 1
fi
for d in "$OUTPUT_DIR" "$TMP_DIR"; do
  if [[ -d "$d" && -n "$(find "$d" -mindepth 1 -print -quit)" ]]; then
    echo "Refusing to overwrite nonempty output/temp directory: $d" >&2; exit 1
  fi
done
mkdir -p "$OUTPUT_DIR" "$TMP_DIR"
START="$(date -u +%FT%TZ)"
LOG_FILE="$LOG_DIR/rmats_$(date -u +%Y%m%dT%H%M%SZ).log"
exec > >(tee -a "$LOG_FILE") 2>&1
printf 'Start UTC: %s\n' "$START"
printf '%s\n' "$START" > "$METADATA_DIR/start_timestamp_utc.txt"
finish() {
  code=$?
  trap - EXIT
  printf 'End UTC: %s; exit status: %s\n' "$(date -u +%FT%TZ)" "$code"
  printf '%s\n' "$(date -u +%FT%TZ)" > "$METADATA_DIR/end_timestamp_utc.txt"
  printf '%s\n' "$code" > "$METADATA_DIR/runner_exit_status.txt"
  exit "$code"
}
trap finish EXIT
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
RMATS="$(command -v rmats.py)"
[[ "$("$RMATS" --version)" == 'v4.4.0' ]] || { echo 'rMATS version must be v4.4.0'; exit 1; }
[[ -r "$GTF" && -s "$GTF" ]] || { echo "GTF missing/empty: $GTF"; exit 1; }
python "$SCRIPT_DIR/validate_rmats_inputs.py" --bam-dir "$BAM_DIR" --gtf "$GTF" --config-dir "$CONFIG_DIR" --metadata-dir "$METADATA_DIR"
[[ -s "$B1_FILE" && -s "$B2_FILE" ]]
conda env export > "$METADATA_DIR/environment.yml"
conda list --explicit > "$METADATA_DIR/conda_explicit_spec.txt"
{ "$RMATS" --version; python --version; samtools --version; conda --version; uname -a; python -c 'import pandas; print("pandas", pandas.__version__)'; } > "$METADATA_DIR/software_versions.txt"
{ printf 'BAM_DIR\t%s\nGTF\t%s\nCONDA_ENV\t%s\nCONDA_PREFIX\t%s\n' "$BAM_DIR" "$GTF" "$CONDA_ENV" "$CONDA_PREFIX"; cat "$CONFIG_DIR/rmats_parameters.tsv"; } > "$METADATA_DIR/executed_configuration.tsv"
sha256sum "$SCRIPT_DIR"/*.py "$SCRIPT_DIR"/*.sh "$CONFIG_DIR/sample_metadata.tsv" "$CONFIG_DIR/rmats_parameters.tsv" > "$METADATA_DIR/analysis_scripts_sha256.txt"
CMD=("$RMATS" --b1 "$B1_FILE" --b2 "$B2_FILE" --gtf "$GTF" -t paired --readLength 150 --libType fr-firststrand --nthread 8 --tstat 8 --anchorLength 1 --cstat 0.0001 --individual-counts --task both --od "$OUTPUT_DIR" --tmp "$TMP_DIR")
printf '%q ' "${CMD[@]}" | tee "$METADATA_DIR/executed_rmats_command.txt"
printf '\n' | tee -a "$METADATA_DIR/executed_rmats_command.txt"
export PYTHONUNBUFFERED=1
"${CMD[@]}"
date -u +%FT%TZ > "$METADATA_DIR/rmats_completed.txt"
python "$SCRIPT_DIR/validate_rmats_inputs.py" --bam-dir "$BAM_DIR" --gtf "$GTF" --config-dir "$CONFIG_DIR" --metadata-dir "$METADATA_DIR" --verify-unchanged
python "$SCRIPT_DIR/qc_rmats_read_outcomes.py" --tmp-dir "$TMP_DIR" --config-dir "$CONFIG_DIR" --output-dir "$SUMMARY_DIR"
python "$SCRIPT_DIR/summarize_rmats_results.py" --rmats-dir "$OUTPUT_DIR" --config-dir "$CONFIG_DIR" --output-dir "$SUMMARY_DIR"
printf '{"status":"complete","completed_utc":"%s"}\n' "$(date -u +%FT%TZ)" > "$METADATA_DIR/analysis_complete.json"
