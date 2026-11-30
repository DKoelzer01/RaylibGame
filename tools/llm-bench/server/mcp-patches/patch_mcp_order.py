"""MCP local_code (#2214): job ids sort in submit order, also within one second (milliseconds before the random
suffix), so a batch runs in the order its chunks were submitted. Idempotent."""
import sys
p = sys.argv[1]; s = open(p).read()
old = '''    jid = time.strftime("%Y%m%d-%H%M%S") + "-" + secrets.token_hex(2)'''
new = '''    jid = time.strftime("%Y%m%d-%H%M%S") + f"{int(time.time() * 1000) % 1000:03d}-" + secrets.token_hex(2)'''
if new in s:
    print("already patched"); sys.exit(0)
assert s.count(old) == 1
open(p, "w").write(s.replace(old, new, 1)); print("patched")
