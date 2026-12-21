---
id: tools-and-ci.contract-slot-queue-line
title: slot.sh queue line format: append-only fields stay backward-compatible
kind: contract
area: tools-and-ci
topics: [slot, tooling, ci]
sources: ["tools/slot.sh", "tools/slot.tests.sh", "#4012"]
paths: ["tools/slot.sh", "tools/slot.tests.sh"]
confidence: code-verified
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
The machine queue (.machine-queue, see tools-and-ci.machine-slot) holds one line per waiting session: name|mins|mode|what|queued|heartbeat, appended by slot.sh with pipes inside `what` sanitized to `/`. Readers take the first five fields, so a line written by an older slot.sh without the heartbeat still parses and gets stamped - new fields go at the end only. An entry whose 6th field is 60 s or more stale is dropped by any slot.sh call (#4012), so a dead requester cannot block the queue. The lock line (.machine-lock) is a different, unchanged format: holder|mode|until|what|session.
