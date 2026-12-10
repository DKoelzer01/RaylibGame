# Session queues (#2466)

> **Retired 2026-12-08.** These queue files are kept for history; the stop hook that read them has been off since
> 2026-12-04, and the first lines are mostly merged work. Work now runs coordinator -> topic subagents -> delegates ->
> code_worker, and what is next comes from `docs/project/roadmap.md` (priorities) and `docs/project/features.md`
> (state per feature). Do not groom these files; change the roadmap instead.


`docs/queues/<area>.txt`: one `#N` per line, first = next; anything after the `#N` is a note; `#` alone starts a comment
only on a line without a number. The coordinator grooms them (two or more open items per area: an empty queue is the
alarm). A session asks `my_queue(area)` (deweyserver MCP) for its next open items, and takes the first when its turn would
otherwise end. Areas: tools-and-ci, lighting, water, ui-ux, progression, space, art, terrain.

**The Stop hook reads these files (#2560).** At every Stop a topic session's queue (read from `origin/staging`) is checked: the
first open item not marked `(blocked: reason)` refuses the stop, whatever the last message says. The session's area comes from
`build/session-area.txt` (one word, written at start or restart) or the first matching line of `docs/queues/areas.txt`
(`cwd regex | area`; the coordinator adds the sibling checkouts). An item the session cannot take goes into
`build/session-blocked.txt` (`#N reason`) with a comment on the issue. An issue labelled `fixed in open PR` or closed does
not count. Keep the first line current: a stale file ends a session early.
