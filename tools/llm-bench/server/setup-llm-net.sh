#!/bin/bash
# Block outbound internet for the local model's Linux user `llm` (research F24): its shell MCP, its file server and
# its login sessions may reach localhost and the LAN only (Prometheus 127.0.0.1:9091, Grafana 192.168.4.29:3030,
# LAN pages for screenshots), so injected instructions can't send anything out. Review, then:
#   sudo bash /home/claude/llm/agent/setup-llm-net.sh
# Lift it for a while (e.g. a pip install as llm):  sudo systemctl set-property --runtime llm-shell-mcp.service IPAddressDeny=
# Undo: sudo rm /etc/systemd/system/{llm-shell-mcp,llm-www}.service.d/60-llm-net.conf /etc/systemd/system/user-<uid>.slice.d/60-llm-net.conf
#       && sudo systemctl daemon-reload && sudo systemctl restart llm-shell-mcp llm-www
set -euo pipefail
[ "$(id -u)" = 0 ] || { echo "run with sudo"; exit 1; }
UID_LLM=$(id -u llm)
RULE='IPAddressDeny=any
IPAddressAllow=localhost 192.168.4.0/24'
for u in llm-shell-mcp.service llm-www.service; do
  mkdir -p /etc/systemd/system/$u.d
  printf '[Service]\n%s\n' "$RULE" > /etc/systemd/system/$u.d/60-llm-net.conf
done
mkdir -p /etc/systemd/system/user-$UID_LLM.slice.d
printf '[Slice]\n%s\n' "$RULE" > /etc/systemd/system/user-$UID_LLM.slice.d/60-llm-net.conf
systemctl daemon-reload
systemctl restart llm-shell-mcp llm-www
sleep 2
systemctl is-active llm-shell-mcp llm-www
echo "LAN (Grafana):   $(sudo -u llm curl -s -o /dev/null -w '%{http_code}' --max-time 5 http://192.168.4.29:3030/login || echo blocked)  (from a login session; the services get the same rule)"
echo "internet:        $(sudo -u llm curl -s -o /dev/null -w '%{http_code}' --max-time 5 https://huggingface.co || echo blocked)"
systemd-run --quiet --wait --pipe --uid=llm -p IPAddressDeny=any -p 'IPAddressAllow=localhost 192.168.4.0/24' \
  curl -s -o /dev/null -w 'internet from a unit with the rule: %{http_code}\n' --max-time 5 https://huggingface.co || echo "internet from a unit with the rule: blocked (expected)"
