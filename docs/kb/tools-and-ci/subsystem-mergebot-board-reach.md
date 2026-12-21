---
id: tools-and-ci.subsystem-mergebot-board-reach
title: Mergebot's runtime reach: GitHub API plus direct sqlite writes to the board db
kind: subsystem
area: tools-and-ci
topics: [mergebot, board, ci]
sources: ["tools/mergebot/mergebot.py", "#4055"]
paths: ["tools/mergebot/mergebot.py"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
What mergebot.py can reach at runtime (tools-and-ci.merge-bot covers the cycle): GitHub's REST/GraphQL API with its own token, and the board by writing the MCP sqlite db directly - board_post inserts into messages and message_reads, the same store the server's board_post writes (BOARD_DB env). There is no board or task API call in the bot.

task_lanes_for opens BOARD_DB read-only (mode=ro, never creates it) and returns [] on sqlite3.Error: an unreadable db degrades to "no lane", it does not crash the bot. Who receives a PR notice (#4055): the lane of a lane task linking that PR; else a branch prefix p1-..p4- maps to coordinator-N; else "dewey".
