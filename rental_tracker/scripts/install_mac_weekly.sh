#!/usr/bin/env bash
# Install a persistent macOS launchd LaunchAgent for weekly Peninsula & South Bay pulls.
# Survives laptop restarts, sleep, and powered-off scheduled windows:
#   - Plist lives in ~/Library/LaunchAgents/ (automatically reloaded on every login).
#   - StartCalendarInterval runs weekly (default Sunday 12:00 PM) and catches up missed sleep runs.
#   - RunAtLoad=true triggers run_weekly_pull.sh on reboot/login; its 6-day SQLite staleness
#     guard catches up missed powered-off Sundays without wasting API calls on mid-week reboots.

set -euo pipefail

LABEL="com.bayrent.rental-tracker.weekly"
PLIST_DIR="${HOME}/Library/LaunchAgents"
PLIST_PATH="${PLIST_DIR}/${LABEL}.plist"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
RUNNER_PATH="${REPO_DIR}/scripts/run_weekly_pull.sh"
CONFIG_PATH="${REPO_DIR}/config.toml"

WEEKDAY=0   # 0 = Sunday, 1 = Monday, ... 6 = Saturday
HOUR=12
MINUTE=0
API_KEY=""
PYTHON_OVERRIDE=""
RUN_NOW=0
UNINSTALL=0
PRINT_PLIST=0

usage() {
  cat <<EOF
Usage: $(basename "$0") [options]

Options:
  --api-key <KEY>     Write HouseData key to git-ignored config.toml (chmod 600)
                      with free/no-credit-card comment and fallback_source="homeharvest".
  --python <PATH>     Explicit Python binary path (default: .venv/bin/python or python3).
  --weekday <0-6>     Day of week for StartCalendarInterval (default: 0 = Sunday).
  --hour <0-23>       Hour in local time (default: 12).
  --minute <0-59>     Minute in local time (default: 0).
  --run-now           Run an immediate test pull (--force) after installing.
  --print-plist       Print the generated LaunchAgent XML plist to stdout and exit.
  --uninstall         Unload and delete the LaunchAgent plist.
  -h, --help          Show this help message.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --api-key)
      API_KEY="$2"
      shift 2
      ;;
    --python)
      PYTHON_OVERRIDE="$2"
      shift 2
      ;;
    --weekday)
      WEEKDAY="$2"
      shift 2
      ;;
    --hour)
      HOUR="$2"
      shift 2
      ;;
    --minute)
      MINUTE="$2"
      shift 2
      ;;
    --run-now)
      RUN_NOW=1
      shift
      ;;
    --print-plist)
      PRINT_PLIST=1
      shift
      ;;
    --uninstall)
      UNINSTALL=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

if [[ "${UNINSTALL}" == "1" ]]; then
  if [[ "$(uname -s)" == "Darwin" ]]; then
    launchctl bootout "gui/$(id -u)/${LABEL}" 2>/dev/null || launchctl unload "${PLIST_PATH}" 2>/dev/null || true
  fi
  rm -f "${PLIST_PATH}"
  echo "Removed LaunchAgent: ${PLIST_PATH}"
  exit 0
fi

# Resolve Python binary at install time so launchd finds the right interpreter after reboot
if [[ -n "${PYTHON_OVERRIDE}" ]]; then
  PY_BIN="${PYTHON_OVERRIDE}"
elif [[ -x "${REPO_DIR}/.venv/bin/python" ]]; then
  PY_BIN="${REPO_DIR}/.venv/bin/python"
else
  PY_BIN="$(command -v python3 || true)"
fi

if [[ -z "${PY_BIN}" ]]; then
  echo "ERROR: Could not locate python3. Pass --python /path/to/python3." >&2
  exit 1
fi

# XML-escape helper for safe plist generation
xml_escape() {
  "${PY_BIN}" -c 'import html, sys; print(html.escape(sys.argv[1], quote=False))' "$1"
}

ESC_REPO="$(xml_escape "${REPO_DIR}")"
ESC_RUNNER="$(xml_escape "${RUNNER_PATH}")"
ESC_PY="$(xml_escape "${PY_BIN}")"
ESC_PATH="$(xml_escape "/opt/homebrew/bin:/usr/local/bin:${HOME}/.pyenv/shims:/usr/bin:/bin:/usr/sbin:/sbin")"
ESC_LOG="$(xml_escape "${REPO_DIR}/logs/launchd.log")"

PLIST_CONTENT="$(cat <<EOF
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>Label</key>
  <string>${LABEL}</string>

  <key>ProgramArguments</key>
  <array>
    <string>/bin/bash</string>
    <string>${ESC_RUNNER}</string>
  </array>

  <key>WorkingDirectory</key>
  <string>${ESC_REPO}</string>

  <key>EnvironmentVariables</key>
  <dict>
    <key>PATH</key>
    <string>${ESC_PATH}</string>
    <key>PYTHON_BIN</key>
    <string>${ESC_PY}</string>
  </dict>

  <!-- Runs weekly (default: Sunday 12:00 PM local time); launchd catches up missed runs after sleep. -->
  <key>StartCalendarInterval</key>
  <dict>
    <key>Weekday</key>
    <integer>${WEEKDAY}</integer>
    <key>Hour</key>
    <integer>${HOUR}</integer>
    <key>Minute</key>
    <integer>${MINUTE}</integer>
  </dict>

  <!-- Also runs at login/reboot so missed powered-off Sundays catch up automatically.
       run_weekly_pull.sh skips execution if a successful pull ran < 6 days ago. -->
  <key>RunAtLoad</key>
  <true/>

  <key>ProcessType</key>
  <string>Background</string>

  <key>StandardOutPath</key>
  <string>${ESC_LOG}</string>

  <key>StandardErrorPath</key>
  <string>${ESC_LOG}</string>
</dict>
</plist>
EOF
)"

if [[ "${PRINT_PLIST}" == "1" ]]; then
  echo "${PLIST_CONTENT}"
  exit 0
fi

if [[ -n "${API_KEY}" ]]; then
  umask 077
  cat > "${CONFIG_PATH}" <<EOF
# Local configuration (git-ignored — do not commit live keys to public repos).
db_path = "./data/rental_tracker.db"
default_source = "housedata"
fallback_source = "homeharvest"
default_preset = "peninsula-south-bay"
default_property_type = "Single Family|Townhouse"

# Free tier: 1,000 lookups/month, completely FREE and NOT tied to a credit card
# (hard pause at limit, zero overages). Keep cap <= 950 for safety buffer.
housedata_monthly_cap = 950
housedata_api_key = "${API_KEY}"

# Optional RentCast (soft limit requiring a card; unused by default).
rentcast_monthly_cap = 45

off_market_grace_runs = 2
relist_gap_days = 30
EOF
  chmod 600 "${CONFIG_PATH}"
  echo "Wrote local git-ignored config: ${CONFIG_PATH} (chmod 600)"
fi

if [[ "$(uname -s)" != "Darwin" ]]; then
  echo "This installer registers a macOS launchd LaunchAgent and must be run on macOS." >&2
  echo "Use --print-plist to preview the XML plist, or see cron.example for Linux cron/systemd." >&2
  exit 1
fi

mkdir -p "${PLIST_DIR}" "${REPO_DIR}/data" "${REPO_DIR}/logs"
chmod +x "${RUNNER_PATH}"
printf '%s\n' "${PLIST_CONTENT}" > "${PLIST_PATH}"

if command -v plutil >/dev/null 2>&1; then
  plutil -lint "${PLIST_PATH}"
fi

GUI_DOMAIN="gui/$(id -u)"
launchctl bootout "${GUI_DOMAIN}/${LABEL}" 2>/dev/null || true
launchctl enable "${GUI_DOMAIN}/${LABEL}" 2>/dev/null || true
if ! launchctl bootstrap "${GUI_DOMAIN}" "${PLIST_PATH}"; then
  # Fallback for older macOS versions
  launchctl load -w "${PLIST_PATH}"
fi

echo ""
echo "Installed persistent macOS LaunchAgent: ${PLIST_PATH}"
echo "  Schedule: Weekday=${WEEKDAY} (0=Sun), ${HOUR}:$(printf '%02d' "${MINUTE}") local time + RunAtLoad catch-up"
echo "  Python:   ${PY_BIN}"
echo "  Logs:     ${REPO_DIR}/logs/weekly_pull.log (and launchd.log)"
echo ""
echo "Verify status:"
echo "  launchctl print ${GUI_DOMAIN}/${LABEL} | head -n 30"
echo "  tail -f \"${REPO_DIR}/logs/weekly_pull.log\""

if [[ "${RUN_NOW}" == "1" ]]; then
  echo ""
  echo "Running initial pull now (--force)..."
  PYTHON_BIN="${PY_BIN}" "${RUNNER_PATH}" --force
fi
