#!/bin/bash
# The unprivileged Linux user `llm` for the local model, its shell/render MCP and its file server (2026-11-28, v2).
# Review, then run on deweyserver:  sudo bash /home/claude/llm/agent/setup-llm-user.sh
# Safe to re-run. Undo: sudo systemctl disable --now llm-shell-mcp llm-www;
#   sudo rm /etc/systemd/system/llm-shell-mcp.service /etc/systemd/system/llm-www.service
#   /etc/systemd/system/user-<uid>.slice.d/50-llm-limits.conf; sudo setfacl -R -x u:llm /home/claude; sudo userdel -r llm
set -euo pipefail
[ "$(id -u)" = 0 ] || { echo "run with sudo"; exit 1; }
CODE=/home/claude/llm/agent          # the MCP's code: maintained by claude, read-only to llm, reloaded on change
CORS="http://192.168.4.29:8095,http://deweyserver:8095,http://localhost:8095"

# 1. The user: own home, no sudo, no docker (docker = root), no claude/dewey groups. Reads logs (systemd-journal).
id llm >/dev/null 2>&1 || useradd --create-home --shell /bin/bash --comment "local model (llama.cpp)" llm
chmod 750 /home/llm
for g in sudo docker adm claude dewey; do gpasswd -d llm "$g" >/dev/null 2>&1 || true; done
usermod -aG systemd-journal llm
UID_LLM=$(id -u llm)

# 2. Caps for its login sessions (ssh/su): 4 cores, 8 GB, 512 processes.
mkdir -p /etc/systemd/system/user-$UID_LLM.slice.d
cat > /etc/systemd/system/user-$UID_LLM.slice.d/50-llm-limits.conf <<EOF
[Slice]
CPUQuota=400%
MemoryMax=8G
TasksMax=512
EOF

# 3. Packages: ACL tools, Python venv, and the system libraries headless Chromium needs (for the screenshot tool).
apt-get install -y -q acl python3.12-venv >/dev/null
install -d -o llm -g llm -m 700 /home/llm/agent
install -d -o llm -g llm -m 755 /home/llm/www
[ -x /home/llm/agent/venv/bin/python ] || sudo -u llm python3 -m venv /home/llm/agent/venv
sudo -u llm /home/llm/agent/venv/bin/pip install -q --disable-pip-version-check mcp==2.3.0 uvicorn watchfiles matplotlib playwright
/home/llm/agent/venv/bin/playwright install-deps chromium >/dev/null
sudo -u llm /home/llm/agent/venv/bin/playwright install chromium >/dev/null
rm -f /home/llm/agent/shell_mcp.py   # v1 copy; the code now runs from $CODE

# 4. Read-only access to the useful parts of /home/claude, never its secrets (MCP tokens, Tailscale keys, service .env
#    files, runner tokens). Traverse-only (x) on the parent folders; read (rX, inherited by new files) on these:
for d in /home/claude /home/claude/mcp-stack /home/claude/runner-stack /home/claude/rg-sandbox /home/claude/monitoring \
         /home/claude/monitoring/grafana /home/claude/runner-stack/cache-1 /home/claude/runner-stack/cache-2 /home/claude/runner-stack/cache-3; do
  [ -d "$d" ] && setfacl -m u:llm:x "$d"
done
for d in /home/claude/llm /home/claude/models /home/claude/mcp-stack/code /home/claude/gpu-test /home/claude/rg-sandbox/logs \
         /home/claude/monitoring/prometheus /home/claude/monitoring/grafana/dashboards /home/claude/monitoring/otel \
         /home/claude/runner-stack/cache-1/summaries /home/claude/runner-stack/cache-2/summaries /home/claude/runner-stack/cache-3/summaries; do
  [ -d "$d" ] && { setfacl -R -m u:llm:rX "$d"; setfacl -R -d -m u:llm:rX "$d"; }
done
setfacl -m u:llm:r /home/claude/monitoring/docker-compose.yml

# 5. Token for the MCP (shown once).
if [ ! -s /home/llm/agent/token.sha256 ]; then
  tok=$(head -c 32 /dev/urandom | base64 | tr -d '/+=\n')
  printf %s "$tok" | sha256sum | cut -d' ' -f1 > /home/llm/agent/token.sha256
  chown llm:llm /home/llm/agent/token.sha256; chmod 600 /home/llm/agent/token.sha256
  echo; echo "Shell MCP token (shown once; paste it into the llama.cpp web UI as the Bearer token):"; echo "  $tok"; echo
fi

# 6. Services. Same caps as login sessions; commands they run inherit them. No GPU devices. No privilege escalation.
HARDEN="NoNewPrivileges=yes
PrivateDevices=yes
PrivateTmp=yes
ProtectSystem=full
CPUQuota=400%
MemoryMax=8G
TasksMax=512
Nice=10"
cat > /etc/systemd/system/llm-shell-mcp.service <<EOF
[Unit]
Description=Shell and render MCP for the local model (runs as user llm)
After=network-online.target
Wants=network-online.target

[Service]
User=llm
Group=llm
WorkingDirectory=/home/llm
Environment=SHELL_MCP_CORS=$CORS
ExecStart=/home/llm/agent/venv/bin/uvicorn shell_mcp:app --app-dir $CODE --reload --reload-dir $CODE --host 0.0.0.0 --port 8766 --log-level warning
Restart=on-failure
RestartSec=5
$HARDEN

[Install]
WantedBy=multi-user.target
EOF
cat > /etc/systemd/system/llm-www.service <<EOF
[Unit]
Description=Read-only file server for the local model's charts, screenshots and pages (/home/llm/www)
After=network-online.target

[Service]
User=llm
Group=llm
ExecStart=/usr/bin/python3 -m http.server 8767 --bind 0.0.0.0 --directory /home/llm/www
Restart=on-failure
$HARDEN

[Install]
WantedBy=multi-user.target
EOF
systemctl daemon-reload
systemctl enable --now llm-shell-mcp llm-www
systemctl restart llm-shell-mcp llm-www
sleep 3
systemctl --no-pager is-active llm-shell-mcp llm-www
curl -s -o /dev/null -w 'shell MCP without token: %{http_code} (401 expected)\n' -X POST http://127.0.0.1:8766/mcp
curl -s -o /dev/null -w 'www: %{http_code}\n' http://127.0.0.1:8767/
echo "groups: $(id llm)"
