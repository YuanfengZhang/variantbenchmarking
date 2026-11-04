#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
BASE="$ROOT/resources/hg002_benchmarking"
cd "$ROOT"
MODE="${1:?用法：run_benchmark.sh small_pass|small_all|sv_bench|sv_refine|sv_wittyer|sv_svanalyzer|sv_bnd|small_region_small|small_region_sv_refine [Nextflow 选项]}"
shift
PARAMS_DIR="${HG002_PARAMS_DIR:-$ROOT/.local/hg002}"
PARAMS_FILE="$PARAMS_DIR/$MODE.params.yaml"
[[ -f "$PARAMS_FILE" ]] || { echo "缺少私有参数文件；请设置 HG002_PARAMS_DIR：$PARAMS_FILE" >&2; exit 1; }
PYTHON="${HG002_PYTHON:-python3}"
"$PYTHON" "$ROOT/scripts/hg002_benchmarking/local_config.py" --check-mode "$MODE"
NEXTFLOW="${NEXTFLOW_CMD:-nextflow}"
command -v "$NEXTFLOW" >/dev/null || { echo "找不到 Nextflow；请设置 PATH 或 NEXTFLOW_CMD" >&2; exit 1; }
export NXF_VER=26.04.6 NXF_OFFLINE=true NXF_ANSI_LOG=false
export TMPDIR="$BASE/tmp" TMP="$BASE/tmp" TEMP="$BASE/tmp"
export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$BASE/java_tmp ${JAVA_TOOL_OPTIONS:-}"
mkdir -p "$TMPDIR" "$BASE/java_tmp" "$BASE/logs" "$ROOT/work/hg002_benchmarking/$MODE"
exec 9>"$BASE/logs/$MODE.lock"
flock -n 9 || { echo "分析 $MODE 已在运行" >&2; exit 1; }
OPTIONS=()
while (($#)); do
    if [[ "$1" == '-resume' ]]; then
        if (( $# == 1 )) || [[ "$2" == -* ]]; then
            if [[ ! -s "$BASE/logs/$MODE.run_name" ]]; then
                shift
                continue
            fi
            RESUME_SELECTOR="$(cat "$BASE/logs/$MODE.run_name")"
        else
            RESUME_SELECTOR="$2"
            shift
        fi
        if [[ "$RESUME_SELECTOR" == 'last' ]]; then
            RESUME_SELECTOR="$(cat "$BASE/logs/$MODE.run_name")"
        fi
        if [[ "$RESUME_SELECTOR" =~ ^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$ ]]; then
            RESUME_ID="$RESUME_SELECTOR"
        else
            RESUME_ID="$(awk -F '\t' -v name="$RESUME_SELECTOR" '$3 == name { id=$6 } END { if (id) print id; else exit 1 }' "$ROOT/.nextflow/history")" || {
                echo "无法将 run name 解析为 UUID：$RESUME_SELECTOR；拒绝回退到其他分析" >&2
                exit 1
            }
        fi
        [[ "$RESUME_ID" =~ ^[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}$ ]] || {
            echo "无效的 Nextflow session UUID：$RESUME_ID" >&2
            exit 1
        }
        OPTIONS+=('-resume' "$RESUME_ID")
    else
        OPTIONS+=("$1")
    fi
    shift
done
RUN_NAME="hg002_${MODE}_$(date +%Y%m%d_%H%M%S)_$$"
printf '%s\n' "$RUN_NAME" > "$BASE/logs/$MODE.run_name"
"$NEXTFLOW" \
    -log "$BASE/logs/$MODE.nextflow.log" run "$ROOT/main.nf" -name "$RUN_NAME" \
    -profile local,docker -c "$BASE/hg002.config" \
    -params-file "$PARAMS_FILE" \
    -work-dir "$ROOT/work/hg002_benchmarking/$MODE" \
    -ansi-log false "${OPTIONS[@]}"
RUN_STATUS="$(awk -F '\t' -v name="$RUN_NAME" '$3 == name { status=$4 } END { print status }' "$ROOT/.nextflow/history")"
if [[ "$RUN_STATUS" != 'OK' ]]; then
    echo "运行 $RUN_NAME 的 history 状态为 ${RUN_STATUS:-缺失}；拒绝将该分析视为成功" >&2
    exit 1
fi
