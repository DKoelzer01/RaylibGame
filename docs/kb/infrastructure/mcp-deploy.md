---
id: infrastructure.mcp-deploy
title: Changing the deweyserver MCP or its bots
kind: recipe
area: infrastructure
confidence: code-verified
sources: ["memory #31", "deweyserver ~/mcp-stack/Dockerfile"]
paths: []
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
topics: [mcp, deploy]
supersedes: []
status: draft
---
`~/mcp-stack/server.py`, `rglib.py`, `rgindex.py` and `rgembed.py` are copied into the image
`local/deweyserver-mcp:0.6.0` (Dockerfile). Containers `mcp` (read_only) and `rgindex` run it.

1. Test first: copy the new files to `/tmp/<dir>` on the host and run them in the image without touching the service:
   `docker run --rm --read-only -v /tmp/<dir>:/t:ro -v <the mounts the code reads, e.g. ~/mcp-stack/code:/code:ro> -w /t --entrypoint python local/deweyserver-mcp:0.6.0 -c '...'`.
2. Back up each file as `<file>.bak-<date>-<tag>` (the folder holds the history of these).
3. Copy in, then `cd ~/mcp-stack && docker compose build mcp && docker compose up -d mcp rgindex`. A few seconds of MCP
   downtime; clients reconnect on their next call.
4. Call the changed tool from a session to check it.

The merge bot (`~/mcp-stack/mergebot/mergebot.py`, container `mergebot`) follows the same back-up-then-restart pattern.
A production change on deweyserver needs the user's OK; new read-only tools asked for by the user count as asked.

Do not: edit files inside the running container (read-only, and lost on rebuild); deploy without the backup; leave a
test container running.

`docker compose restart mcp` loads nothing new: server.py is baked into the image (local/deweyserver-mcp:0.6.0, `build: .`). Deploy with `docker compose config -q && docker compose build mcp && docker compose up -d mcp`, then check a new string with `docker exec mcp grep -c '<string>' /app/server.py` (2026-12-14: two announced restarts deployed nothing). The Duet bridge (duet-stack/duet.py) is a bind mount, so `docker compose restart duet` is enough; its tool list is generated: change DUET_TOOLS in both duet-stack/gen_tools.py and mcp-stack/server.py, then run gen_tools.py.
