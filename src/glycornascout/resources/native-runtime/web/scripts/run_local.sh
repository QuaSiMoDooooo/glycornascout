#!/usr/bin/env bash
# Purpose: Start the local Flask service and its isolated MongoDB when needed
# Created: 2026-10-11
# Creator: Quasimodo
# Last modified: 2026-11-08
set -euo pipefail

SERVER_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PROJECT_ROOT="$(cd "$SERVER_ROOT/../../.." && pwd)"
MONGO_URI="${GLYCO_MONGO_URI:-mongodb://127.0.0.1:27026/}"
export GLYCO_MONGO_URI="$MONGO_URI"
export GLYCO_MONGO_DB="${GLYCO_MONGO_DB:-glycorna_webserver}"
export GLYCO_RUNTIME="${GLYCO_RUNTIME:-$SERVER_ROOT/runtime}"
# Update checks are unrelated to local scientific analysis and require network access.
export SALMON_NO_VERSION_CHECK=1
# R's session information must not discover the timezone through system D-Bus.
export TZ="${TZ:-Asia/Shanghai}"
if [[ -r "$SERVER_ROOT/runtime/email.env" ]]; then
  source "$SERVER_ROOT/runtime/email.env"
fi

if ! conda run -n glycorna python -c 'import os; from pymongo import MongoClient; MongoClient(os.environ["GLYCO_MONGO_URI"], serverSelectionTimeoutMS=15000, connectTimeoutMS=5000, socketTimeoutMS=15000).admin.command("ping")' >/dev/null 2>&1; then
  if [[ "$MONGO_URI" != "mongodb://127.0.0.1:27026/" ]]; then
    echo "Configured MongoDB is unavailable: $MONGO_URI" >&2
    exit 1
  fi
  # A slow existing database must not trigger a duplicate daemon on its data.
  if [[ -n "$(ss -ltnH '( sport = :27026 )')" ]]; then
    echo "MongoDB is already listening on 127.0.0.1:27026 but did not answer; preserving the existing process" >&2
    exit 1
  fi
  MONGOD_BIN="$(command -v mongod || true)"
  if [[ -z "$MONGOD_BIN" ]]; then
    MONGOD_BIN="$PROJECT_ROOT/PepturbDB/bin/mongodb-8.0.5/bin/mongod"
  fi
  [[ -x "$MONGOD_BIN" ]] || { echo "mongod executable not found" >&2; exit 1; }
  mkdir -p "$GLYCO_RUNTIME/mongo"
  "$MONGOD_BIN" --dbpath "$GLYCO_RUNTIME/mongo" --logpath "$GLYCO_RUNTIME/mongo.log" --bind_ip 127.0.0.1 --port 27026 --fork
fi

cd "$SERVER_ROOT"
exec conda run -n glycorna python "$SERVER_ROOT/scripts/start-configured-server.py"
