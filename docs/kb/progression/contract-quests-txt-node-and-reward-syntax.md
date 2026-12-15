---
id: progression.contract-quests-txt-node-and-reward-syntax
title: quests.txt node lines and reward syntax in src/space/questtree.cpp
kind: contract
area: progression
topics: [quests, data, quest-tree]
sources: [src/space/questtree.cpp, resources/data/quests.txt, "#3893"]
paths: [resources/data/quests.txt, src/space/questtree.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-progression-cards-3893zzi
status: draft
---

Load() in src/space/questtree.cpp reads resources/data/quests.txt. A line starting with '#' is skipped; each line is split on '|'. A "line" line takes at least four cells: id, name, color "r,g,b", and an optional fifth cell "hidden". A "node" line takes at least seven cells or is skipped: id | line | requires | task | title | reward.

The requires cell is comma-separated: empty tokens and "-" are skipped; "tier N" raises the node's tier requirement (the maximum of several); other tokens are required node ids. The task cell is parsed with sscanf "%31s %63s %lf" (kind, target, count); a line whose task yields fewer than one field skips the node; a missing target becomes ""; a missing count becomes 1.0. The reward cell is comma-separated tokens, each parsed with sscanf "%63s %d" (item id, count); a missing count becomes 1; "-" is skipped.

At completion (QuestTree_Update) a reward is granted only if itemDB.find(item) finds the id; an unknown reward id grants nothing. Completion is tracked per node id: Done() is the selected quest book's treeDone set (src/space/survival.h).

Layout: a node's row is the maximum of its tier requirement row (reqTier) and one row below the row of its deepest required node, or 0 when neither applies. The row map and the sibling index (sibOf) are both filled while nodes are read in file order, so both depend on declaration order: a required node must be declared earlier than the nodes that require it. A node's column is its line's start column plus its sibling index within its row; lines take start columns in declaration order.
