"""MCP code_worker (#2618): the description gives the size limit (300 changed lines), how to split a larger task into
a batch, the order/dependency rule (a chunk that needs a left-out chunk is `skipped`) and the 60-step cap. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
if "300 changed lines" in s:
    print("already patched"); sys.exit(0)
old = '''    like a Sonnet implementation subagent you must review: one function, one data change or one test; you design it.
'''
assert s.count(old) == 1
s = s.replace(old, old + '''    - size: a chunk's diff must stay under 300 changed lines (more comes back `too_large`, nothing applied); aim for
      50-150: one function, one struct and its parser, one test. The agent stops after 60 steps: a chunk that needs
      more is too big or underspecified.
    - a larger task (a new module, a feature): split it into several chunks in ONE batch, e.g. (1) the header with the
      types and signatures, (2) one chunk per function or .cpp part, (3) the data file, (4) the test. Write the shared
      declarations into the specs (names, signatures, file names), so no chunk has anything left to guess.
''', 1)
old = '''    - batch (optional): a name shared by independent chunks you submit together (different functions or tests). They
      run in submit order, each on top of the batch's chunks that passed so far, so they never conflict; one that fails
      is left out. When the batch's queue is empty, every passed chunk's test runs on the combined result.
'''
assert s.count(old) == 1
s = s.replace(old, '''    - batch (optional): a name shared by the chunks you submit together. They run in submit order, each on top of the
      batch's chunks that passed so far, so they never conflict; one that fails is left out. Submit the pieces others
      build on first. A later chunk that shares a file with a left-out chunk, or names one of its files in its spec,
      ends at once as `skipped` (its summary names the chunk it depends on): fix or split that chunk and resubmit both
      under a NEW batch name (a batch remembers what it left out).
      When the batch's queue is empty, every passed chunk's test runs on the combined result.
''', 1)
old = '''    (tests_pass, tests_fail, build_fail, out_of_scope, too_large, no_change), test runs'''
assert s.count(old) == 1
s = s.replace(old, '''    (tests_pass, tests_fail, build_fail, out_of_scope, too_large, no_change, test_passes_on_base, skipped), test runs''', 1)
s = s.replace('version="0.11.0"', 'version="0.12.0"', 1)
open(p, "w").write(s); print("patched")
