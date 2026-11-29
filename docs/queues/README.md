# Session queues (#2466)

`docs/queues/<area>.txt`: one `#N` per line, first = next; anything after the `#N` is a note; `#` alone starts a comment
only on a line without a number. The coordinator grooms them (two or more open items per area: an empty queue is the
alarm). A session asks `my_queue(area)` (deweyserver MCP) for its next open items, and takes the first when its turn would
otherwise end. Areas: tools-and-ci, lighting, water, ui-ux, progression, space, art, terrain.
