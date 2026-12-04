---
id: infrastructure.mcp-deploy
title: Changing the deweyserver MCP or its bots
kind: recipe
area: infrastructure
confidence: code-verified
sources: ["memory #31", "deweyserver ~/mcp-stack/Dockerfile"]
paths: []
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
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
