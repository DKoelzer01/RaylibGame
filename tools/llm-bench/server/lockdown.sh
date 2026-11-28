#!/bin/bash
# Lock down the local model's server (research F21-F23, #2213 follow-up): API key, LAN bind, same-origin CORS, the
# official chat template, model checksums, -cms 2048; switch every client to the key. Leaves the 9B running.
set -e
cd ~/llm
mkdir -p secrets templates; chmod 700 secrets
umask 077
[ -s secrets/api-key ] || head -c 32 /dev/urandom | base64 | tr -d '/+=\n' > secrets/api-key
printf 'LLM_API_KEY=%s\n' "$(cat secrets/api-key)" > secrets/api-key.env
umask 022
# model checksums (verified against Hugging Face on 2026-11-27)
(cd ~/models && sha256sum *.gguf > SHA256SUMS && cat SHA256SUMS | awk '{print substr($1,1,12), $2}')
# official chat templates from the Qwen repos (the template embedded in a GGUF can carry anything, F23)
get_tpl() {  # repo out
  curl -sfL "https://huggingface.co/$1/raw/main/chat_template.jinja" -o "templates/$2" ||
  curl -sfL "https://huggingface.co/$1/raw/main/tokenizer_config.json" | jq -r '.chat_template // empty' > "templates/$2"
  [ -s "templates/$2" ] && echo "template $2: $(wc -c < templates/$2) bytes, sha256 $(sha256sum templates/$2 | cut -c1-12)" || { rm -f "templates/$2"; echo "template $2: NOT FOUND"; }
}
get_tpl Qwen/Qwen3.5-9B qwen3.5-9b.jinja
get_tpl Qwen/Qwen3.6-35B-A3B qwen3.6-35b-a3b.jinja
cp -p docker-compose.yml docker-compose.yml.bak-2026-11-28-lockdown
python3 - <<'EOF'
p = "docker-compose.yml"; s = open(p).read()
import os
s = s.replace('  ports: ["8095:8080"]', '  ports: ["192.168.4.29:8095:8080"]   # LAN address only (no other interface)', 1)
s = s.replace('volumes: ["/home/claude/models:/models:ro", "./webui-config.json:/config/webui-config.json:ro"]',
              'volumes: ["/home/claude/models:/models:ro", "./webui-config.json:/config/webui-config.json:ro",\n'
              '            "./secrets/api-key:/config/api-key:ro", "./templates:/templates:ro"]', 1)
sec = "--api-key-file /config/api-key --cors-origins localhost -cms 2048"
tpl9 = " --chat-template-file /templates/qwen3.5-9b.jinja" if os.path.exists("templates/qwen3.5-9b.jinja") else ""
tpl35 = " --chat-template-file /templates/qwen3.6-35b-a3b.jinja" if os.path.exists("templates/qwen3.6-35b-a3b.jinja") else ""
out = []
for line in s.split("\n"):
    if "--host 0.0.0.0 --port 8080" in line and "--api-key-file" not in line:
        line = line.replace("--host 0.0.0.0", sec + " --host 0.0.0.0")
    if "-m /models/Qwen3.5-9B" in line and "--chat-template-file" not in line:
        line = line.rstrip() + tpl9
    if "-m /models/Qwen3.6-35B" in line and "--chat-template-file" not in line:
        line = line.rstrip() + tpl35
    out.append(line)
open(p, "w").write("\n".join(out))
EOF
docker compose --profile small config -q && echo compose-ok
grep -cE 'api-key-file' docker-compose.yml
# Prometheus scrapes llama.cpp with the key
M=~/monitoring
cp secrets/api-key $M/prometheus/llama-api-key; chmod 600 $M/prometheus/llama-api-key
python3 - <<'EOF'
import os
p = os.path.expanduser("~/monitoring/prometheus/prometheus.yml"); s = open(p).read()
old = '  - job_name: llamacpp            # llama-server --metrics (port 8095 on the host; down when the model isn\'t running)\n    static_configs: [{targets: ["host.docker.internal:8095"], labels: {gpu: "3070ti"}}]'
if old in s:
    s = s.replace(old, '  - job_name: llamacpp            # llama-server --metrics (LAN address, API key; down when the model isn\'t running)\n'
                  '    authorization: {credentials_file: /etc/prometheus/llama-api-key}\n'
                  '    static_configs: [{targets: ["192.168.4.29:8095"], labels: {gpu: "3070ti"}}]')
    open(p, "w").write(s); print("prometheus edited")
EOF
# the bench and its quick speed test
for f in run.sh bin/mini_agent.py bin/aider_agent.sh; do tr -d '\r' < /tmp/llmb/deploy/$(basename $f) > bench/$f.new && mv -f bench/$f.new bench/$f; done
chmod +x bench/run.sh bench/bin/aider_agent.sh
sed -i 's|URL=http://127.0.0.1:8095|URL=http://192.168.4.29:8095; KEY=$(cat ~/llm/secrets/api-key)|; s|curl -s \$URL/completion|curl -s -H "Authorization: Bearer $KEY" $URL/completion|; s|curl -sf \$URL/health|curl -sf $URL/health|' bench.sh
# the MCP's local_summarize: the key in services.env, sent per request
grep -q '^LOCAL_LLM_KEY=' ~/mcp-stack/config/services.env || printf 'LOCAL_LLM_KEY=%s\n' "$(cat secrets/api-key)" >> ~/mcp-stack/config/services.env
(cd ~/mcp-stack && cp -p server.py server.py.bak-2026-11-28-llmkey && python3 /tmp/llmb/patch_mcp_key.py server.py && python3 -m py_compile server.py \
  && docker compose build -q mcp && docker compose up -d --no-deps mcp 2>&1 | tail -1)
# restart: the model with the key, then Prometheus
docker compose --profile small up -d --force-recreate 2>&1 | tail -1
for i in $(seq 60); do curl -sf http://192.168.4.29:8095/health >/dev/null && break; sleep 2; done
(cd $M && docker compose up -d --force-recreate prometheus 2>&1 | tail -1)
K=$(cat secrets/api-key)
echo "== checks"
echo "no key: $(curl -s -o /dev/null -w '%{http_code}' http://192.168.4.29:8095/v1/models) (401 expected)"
echo "key:    $(curl -s -o /dev/null -w '%{http_code}' -H "Authorization: Bearer $K" http://192.168.4.29:8095/v1/models)"
echo "other origin CORS header: '$(curl -s -D - -o /dev/null -H 'Origin: http://evil.example' -H "Authorization: Bearer $K" http://192.168.4.29:8095/v1/models | grep -i '^access-control-allow-origin' | tr -d '\r')' (empty expected)"
echo "web UI page: $(curl -s -o /dev/null -w '%{http_code}' http://192.168.4.29:8095/)"
echo "localhost (not bound): $(curl -s -o /dev/null -w '%{http_code}' --max-time 3 http://127.0.0.1:8095/health || true)"
curl -s -H "Authorization: Bearer $K" http://192.168.4.29:8095/props | jq -r '.chat_template' | sha256sum | cut -c1-12 | sed 's/^/served template sha256 /'
~/llm/bench.sh 1 100 | head -1
sleep 20; curl -s 127.0.0.1:9091/api/v1/targets | jq -r '.data.activeTargets[] | select(.labels.job=="llamacpp") | "prometheus llamacpp: \(.health) \(.lastError)"'
