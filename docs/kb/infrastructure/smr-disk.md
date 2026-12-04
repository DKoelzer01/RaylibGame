---
id: infrastructure.smr-disk
title: /mnt/storage is an SMR disk: big writes stall the share
kind: gotcha
area: infrastructure
topics: [storage, samba]
sources: ["memory #39", "#2983"]
paths: []
confidence: code-verified
verified: 2026-12-04 dbee6a5e Deweyserver Infrastructure
status: draft
---
Sustained writes (model downloads, 35-87 MB/s) to the 8 TB Seagate ST8000DM004 pushed its average wait to 135-215 ms and SMB clients dropped open files (2026-12-03). Download large files to the NVMe (`~/llm-nvme`) first and move them when the share is quiet. On the PC, copy a model off Z: before loading it: llama-server memory-maps it and crashes on a reconnect (0xc0000006).
