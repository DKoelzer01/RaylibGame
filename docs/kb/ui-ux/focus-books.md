---
id: ui-ux.focus-books
title: Focus books - where spell programs are stored, saved and sent
kind: subsystem
area: ui-ux
topics: [magic, spells, saves, multiplayer]
sources: [src/space/focusbooks.h, src/space/foci.h, src/engine/netproto.h, src/space/spellhost.h, "#2595", "#2922"]
paths: [src/space/focusbooks.h, src/space/focusbooks.cpp, src/space/foci.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
A focus item (wand, staff, scepter) does not carry its programs. An item record is too short (511 characters in a save slot and a grave token, 255 on the wire), so an inscribed focus carries only `b=<book id in base 36>` (at most 9 characters) and the program texts sit in the focus book table (`src/space/focusbooks.h`), owned by the server and saved in each PLAYER RECORD (`FocusBooks_Save` is called from playerrecord.cpp, `FocusBooks_LoadLine` reads it back), not the main world file.

**API:** `FocusBooks_New()` (id never 0, never reused), `FocusBooks_Has`, `FocusBooks_Get(book, slot)`, `FocusBooks_Set(book, slot, canonical)` (false for an unknown book, a bad slot, or text that is too long or holds white space or control characters), `FocusBooks_Mirror` (a client's copy: creates the book id the server named), `FocusBooks_Clear`, `FocusBooks_Count`. `Focus_BookId(record)`, `Focus_Record(book)`, `Focus_Program(focusType, book, slot)`.

**Limits:** `kFocusBookSlots = 6` (the scepter's slot count; `kFocusSlots = 6` on the wire), `kFocusBookProgramChars = 415`, `kFocusBookMax = 100000` books in a save.

**Plain focus** (book 0, no record): a plain wand casts the starter spell from slot 0; a plain staff or scepter has empty slots. The first inscribe converts a plain copy to a new book (`SpellEditResult { ok, error, book, converted }`).

**Save block:** `focus_books <next id>`, one `fb <id> <slot> <program>` line per filled slot, `focus_books_end`; nothing when empty. `FocusBooks_Save(f)`, `FocusBooks_LoadLine(tok, f)` in the world loader. A bad block clears the table.

**Wire:** `FocusEdit` (client -> server, guard 2 a second, burst 6) and `FocusSlot` (server -> client), protocol 84 (#2595).

**Unit tests:** `FocusBooks.NewBooksAreNonZeroAndNeverReused`, `SetGetAndClearASlot`, `SetRefusesWhatCannotBeStored`, `TheRecordIsBaseThirtySixAndShort`, `TextRoundTripsWithTheNextId`, `ABadBlockLoadsNothing`.

**Open:** books of destroyed items are never removed; the sweep is issue #2922 (Spell phase 4: focus-book sweep for destroyed items), not on staging.
