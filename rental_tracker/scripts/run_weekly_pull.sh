#!/usr/bin/env bash
# Portable weekly rental pull wrapper (macOS + Linux).
# Safe to run on launchd StartCalendarInterval AND RunAtLoad (after laptop restarts):
#   1. Atomic mkdir lock prevents overlapping runs (no GNU flock needed on macOS).
#   2. SQLite staleness guard skips re-pulling if a successful pull happened recently.
#   3. Post-boot network wait gives Wi-Fi time to reconnect right after login/restart.
#   4. Runs HouseData (free, no card) with automatic HomeHarvest fallback on failure.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

export PATH="/opt/homebrew/bin:/usr/local/bin:${HOME}/.pyenv/shims:${PATH}:/usr/bin:/bin"

# Optional local secrets file (git-ignored)
if [[ -f "${REPO_DIR}/.env" ]]; then
  set -a
  # shellcheck disable=SC1091
  source "${REPO_DIR}/.env"
  set +a
fi

DB_PATH="${RENTAL_TRACKER_DB:-${REPO_DIR}/data/rental_tracker.db}"
CONFIG_PATH="${RENTAL_TRACKER_CONFIG:-${REPO_DIR}/config.toml}"
LOG_DIR="${REPO_DIR}/logs"
LOG_FILE="${LOG_DIR}/weekly_pull.log"
LOCK_DIR="${REPO_DIR}/data/.weekly_pull.lock"

FORCE="${FORCE_PULL:-0}"
MIN_AGE_DAYS="${MIN_AGE_DAYS:-6}"
WAIT_NETWORK_SECS="${WAIT_NETWORK_SECS:-60}"
EXTRA_ARGS=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --force)
      FORCE=1
      shift
      ;;
    --min-age-days)
      MIN_AGE_DAYS="$2"
      shift 2
      ;;
    --wait-network)
      WAIT_NETWORK_SECS="$2"
      shift 2
      ;;
    *)
      EXTRA_ARGS+=("$1")
      shift
      ;;
  esac
done

mkdir -p "$(dirname "${DB_PATH}")" "${LOG_DIR}"

# Resolve Python interpreter cleanly (survives launchd minimal environment after reboot)
if [[ -n "${PYTHON_BIN:-}" ]]; then
  PY_BIN="${PYTHON_BIN}"
elif [[ -x "${REPO_DIR}/.venv/bin/python" ]]; then
  PY_BIN="${REPO_DIR}/.venv/bin/python"
else
  PY_BIN="$(command -v python3 || true)"
fi

if [[ -z "${PY_BIN}" || ! -x "${PY_BIN}" ]]; then
  echo "[$(date '+%Y-%m-%d %H:%M:%S %Z')] ERROR: python3 not found (set PYTHON_BIN)." >> "${LOG_FILE}"
  exit 1
fi

log() {
  local msg="[$(date '+%Y-%m-%d %H:%M:%S %Z')] $*"
  echo "${msg}" >> "${LOG_FILE}"
  if [[ -t 1 ]]; then
    echo "${msg}"
  fi
}

# Atomic mkdir lock (clears stale lock if owning PID is no longer running)
if ! mkdir "${LOCK_DIR}" 2>/dev/null; then
  if [[ -f "${LOCK_DIR}/pid" ]]; then
    OLD_PID="$(cat "${LOCK_DIR}/pid" 2>/dev/null || true)"
    if [[ -n "${OLD_PID}" ]] && ! kill -0 "${OLD_PID}" 2>/dev/null; then
      log "Removing stale lock from dead PID ${OLD_PID}"
      rm -rf "${LOCK_DIR}"
      mkdir "${LOCK_DIR}"
    else
      log "Skipping weekly pull: another run is already active (PID ${OLD_PID:-unknown})."
      exit 0
    fi
  else
    log "Skipping weekly pull: lock directory exists (${LOCK_DIR})."
    exit 0
  fi
fi
echo "$$" > "${LOCK_DIR}/pid"
cleanup() {
  rm -rf "${LOCK_DIR}"
}
trap cleanup EXIT

# Weekly staleness guard: makes RunAtLoad=true safe across mid-week laptop restarts
if [[ "${FORCE}" != "1" && "${MIN_AGE_DAYS}" -gt 0 && -f "${DB_PATH}" ]]; then
  CHECK_OUTPUT="$(
    "${PY_BIN}" - "${DB_PATH}" "${MIN_AGE_DAYS}" <<'PYEOF'
import sqlite3, sys
from datetime import datetime, timezone

db_path = sys.argv[1]
min_age_days = float(sys.argv[2])

try:
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    row = conn.execute(
        """
        SELECT MAX(finished_at)
        FROM ingestion_runs
        WHERE status = 'success'
          AND source IN ('housedata', 'homeharvest', 'rentcast')
          AND query_scope LIKE 'peninsula-south-bay%'
        """
    ).fetchone()
    conn.close()
except Exception:
    print("RUN:db_check_skipped")
    sys.exit(0)

last_ts = row[0] if row else None
if not last_ts:
    print("RUN:no_previous_success")
    sys.exit(0)

try:
    ts_str = str(last_ts).replace("Z", "+00:00")
    last_dt = datetime.fromisoformat(ts_str)
    if last_dt.tzinfo is None:
        last_dt = last_dt.replace(tzinfo=timezone.utc)
    age_days = (datetime.now(timezone.utc) - last_dt).total_seconds() / 86400.0
except ValueError:
    print("RUN:invalid_timestamp")
    sys.exit(0)

if age_days < min_age_days:
    print(f"SKIP:{age_days:.2f}")
else:
    print(f"RUN:{age_days:.2f}")
PYEOF
  )"
  if [[ "${CHECK_OUTPUT}" == SKIP:* ]]; then
    AGE="${CHECK_OUTPUT#SKIP:}"
    log "Skipping weekly pull: last successful pull was ${AGE}d ago (< ${MIN_AGE_DAYS}d). Pass --force to override."
    exit 0
  fi
fi

# Wait briefly for Wi-Fi / DNS after laptop restart or wake from sleep
if [[ "${WAIT_NETWORK_SECS}" -gt 0 ]]; then
  WAITED=0
  NET_OK=0
  while [[ "${WAITED}" -le "${WAIT_NETWORK_SECS}" ]]; do
    if "${PY_BIN}" -c "import socket
for host in ('api.housedata.dev', 'www.realtor.com'):
    try:
        socket.getaddrinfo(host, 443)
        raise SystemExit(0)
    except OSError:
        pass
raise SystemExit(1)" 2>/dev/null; then
      NET_OK=1
      break
    fi
    if [[ "${WAITED}" -ge "${WAIT_NETWORK_SECS}" ]]; then
      break
    fi
    sleep 5
    WAITED=$((WAITED + 5))
  done
  if [[ "${NET_OK}" != "1" ]]; then
    log "Warning: DNS still unreachable after ${WAIT_NETWORK_SECS}s; attempting pull anyway."
  elif [[ "${WAITED}" -gt 0 ]]; then
    log "Network ready after waiting ${WAITED}s."
  fi
fi

CMD=(
  "${PY_BIN}" -m rental_tracker
  --db "${DB_PATH}"
  --config "${CONFIG_PATH}"
  pull
  --source housedata
  --fallback homeharvest
  --preset peninsula-south-bay
  --max-requests 12
)
if [[ ${#EXTRA_ARGS[@]} -gt 0 ]]; then
  CMD+=("${EXTRA_ARGS[@]}")
fi

log "Starting weekly pull (Python: ${PY_BIN}, DB: ${DB_PATH})"
set +e
if [[ -t 1 ]]; then
  PYTHONPATH="${REPO_DIR}/src" "${CMD[@]}" 2>&1 | tee -a "${LOG_FILE}"
  EXIT_CODE=${PIPESTATUS[0]}
else
  PYTHONPATH="${REPO_DIR}/src" "${CMD[@]}" >> "${LOG_FILE}" 2>&1
  EXIT_CODE=$?
fi
set -e

log "Finished weekly pull with exit code ${EXIT_CODE}."
exit "${EXIT_CODE}"
