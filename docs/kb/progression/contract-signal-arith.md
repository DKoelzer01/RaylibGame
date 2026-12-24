---
id: progression.contract-signal-arith
title: "Signal_Arith operands: the result is b op c, a is the output id"
kind: contract
area: progression
areas: [progression]
topics: [signals, factory]
sources: [src/engine/signalsim.cpp:Signal_Arith, src/engine/signalsim.h:Signal_Arith, "#5661"]
paths: [src/engine/signalsim.cpp, src/engine/signalsim.h]
confidence: code-verified
supersedes: []
verified: 2026-12-23 1ab1c0ff coordinator-8
status: draft
---
`Signal_Arith(net, a, op, b, c)` in src/engine/signalsim.cpp returns one `Signal`:

- `a` is only the result's signal id. Its value on the network is never read.
- All four operations compute value(`b`) op value(`c`): op 0 add, 1 subtract, 2 multiply, 3 divide. Any other op gives 0.
- A signal missing from the network reads 0.
- Division by 0 gives 0; otherwise it truncates toward zero (C++ integer division).
- The result is clamped at the high end only, to `kSignalLimit` (2147483647).

`TEST(Signal, ArithOps)` uses three different signals for a, b and c, so reading `a` as an operand fails it.

No game code calls it yet: the only callers are that test (checked at the verified commit). The convention is from
#5661 (all four operations read `b` and `c`).
