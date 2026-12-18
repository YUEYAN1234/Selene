#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
HOST="${SELENE_HOST:-127.0.0.1}"
PORT="${PORT:-8765}"
if pgrep -f "uvicorn backend.app:app .*--port $PORT( |$)" >/dev/null 2>&1; then
  echo "Selene 服务已在运行：http://$HOST:$PORT/"
  exit 0
fi
exec .venv/bin/uvicorn backend.app:app --host "$HOST" --port "$PORT"
