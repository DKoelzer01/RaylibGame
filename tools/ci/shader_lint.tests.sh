#!/bin/bash
# (#3335) Tests for tools/ci/shader_lint.sh: planted lines are errors against BASE, the same lines are warnings in
#   BASE (or with no BASE), comments and the shader-lint-ok: escape are ignored, and the summary line has its shape.
#   bash tools/ci/shader_lint.tests.sh      exit 0 = every case behaved
root=$(cd "$(dirname "$0")/../.." && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
# The lint script scans the tree SHADER_LINT_ROOT names, so the harness plants files in a throwaway checkout.
lint() { SHADER_LINT_ROOT="$tmp/t" bash "$root/tools/ci/shader_lint.sh" "$@" ; }

# A throwaway checkout: resources/shadow.glsl is the include target the base shaders pull in.
mkrepo() { rm -rf "$tmp/t"; mkdir -p "$tmp/t/resources"
    printf 'float f;\n' > "$tmp/t/resources/shadow.glsl"
    printf '#version 330\n#include "shadow.glsl"\nuniform sampler2DShadow shadowMap;\n' > "$tmp/t/resources/ok.fs"
    git -C "$tmp/t" init -q
    git -C "$tmp/t" config core.autocrlf false
    git -C "$tmp/t" add -A
    git -C "$tmp/t" -c user.email=t@t -c user.name=t commit -qm base
    BASE=$(git -C "$tmp/t" rev-parse HEAD); }

# name, wanted exit code, wanted output pattern ("" = any), [base|nobase]
run() { local name=$1 want_rc=$2 want=$3 mode=${4:-base} rc
    if [ "$mode" = nobase ]; then lint > "$tmp/out.txt" 2>&1
    else lint "$BASE" > "$tmp/out.txt" 2>&1
    fi
    rc=$?
    if [ $rc -eq $want_rc ] && { [ -z "$want" ] || grep -Eq "$want" "$tmp/out.txt"; }; then echo "ok   $name"
    else echo "FAIL $name: exit $rc (wanted $want_rc), wanted /$want/"; sed 's/^/     /' "$tmp/out.txt"; fail=1; fi; }

# 1 R1: a depth-compare map read as a plain sampler2D
mkrepo; printf 'uniform sampler2D shadowMapNear;\n' > "$tmp/t/resources/a.fs"
run "R1+: a shadow map as plain sampler2D -> error" 1 '::error.*R1:'
mkrepo; printf 'uniform sampler2DShadow shadowMapNear;\n' > "$tmp/t/resources/a.fs"
run "R1-: the map as sampler2DShadow -> pass" 0 ''
mkrepo; printf 'uniform sampler2D albedoTex;\n' > "$tmp/t/resources/a.fs"
run "R1-: a plain sampler2D that is not a shadow map -> pass" 0 ''
mkrepo; printf '// uniform sampler2D shadowMapNear;\n' > "$tmp/t/resources/a.fs"
run "R1-: the plain sampler text only in a comment -> pass" 0 ''

# 2 R2: #include targets HotShader can expand
mkrepo; printf '#include "missing.glsl"\n' > "$tmp/t/resources/b.fs"
run "R2+: a quoted include target that does not exist -> error" 1 '::error.*R2:'
mkrepo; printf '#include <x.glsl>\n' > "$tmp/t/resources/b.fs"
run "R2+: an include with no quoted file -> error" 1 '::error.*R2:'
mkrepo; printf '#include "shadow.glsl"\n' > "$tmp/t/resources/b.fs"
run "R2-: a quoted include target that exists -> pass" 0 ''
mkrepo; mkdir -p "$tmp/t/resources/compute"; printf '#include "../shadow.glsl"\n' > "$tmp/t/resources/compute/c.comp"
run "R2-: a quoted include target in a subfolder -> pass" 0 ''

# 3 R3: the GL 4.3 floor
mkrepo; printf '#version 450\n' > "$tmp/t/resources/d.fs"
run "R3+: #version 450 -> error" 1 '::error.*R3:'
mkrepo; printf '#version 460 core\n' > "$tmp/t/resources/d.fs"
run "R3+: #version 460 core -> error" 1 '::error.*R3:'
mkrepo; printf '#version 430\n' > "$tmp/t/resources/d.fs"
run "R3-: #version 430 is the floor -> pass" 0 ''
mkrepo; printf '#version 330\n' > "$tmp/t/resources/d.fs"
run "R3-: #version 330 -> pass" 0 ''
mkrepo; printf '#version 450 // shader-lint-ok: gated by GL_Caps\n' > "$tmp/t/resources/d.fs"
run "R3-: #version 450 with the shader-lint-ok: escape -> pass" 0 ''

# 4 R4: an extension needs a GL_Caps gate
mkrepo; printf '#extension GL_ARB_foo : require\n' > "$tmp/t/resources/e.fs"
run "R4+: #extension without a gate -> error" 1 '::error.*R4:'
mkrepo; printf '#extension GL_ARB_foo : require // shader-lint-ok: GL_Caps().foo\n' > "$tmp/t/resources/e.fs"
run "R4-: #extension with the shader-lint-ok: escape -> pass" 0 ''

# 5 R5: fast math breaks CPU/GPU bit-exactness
mkrepo; printf '#pragma optionNV(fastmath on)\n' > "$tmp/t/resources/f.fs"
run "R5+: fastmath on -> error" 1 '::error.*R5:'
mkrepo; printf '#pragma optionNV(fastmath off)\n' > "$tmp/t/resources/f.fs"
run "R5-: fastmath off -> pass" 0 ''

# 6 R6: legacy GLSL names, whole-word only
mkrepo; printf 'gl_FragColor = x;\n' > "$tmp/t/resources/g.fs"
run "R6+: gl_FragColor -> error" 1 '::error.*R6:'
mkrepo; printf 'vec4 c = texture2D(t, uv);\n' > "$tmp/t/resources/g.fs"
run "R6+: texture2D -> error" 1 '::error.*R6:'
mkrepo; printf 'varying vec2 uv;\n' > "$tmp/t/resources/g.fs"
run "R6+: varying -> error" 1 '::error.*R6:'
mkrepo; printf 'vec4 c = texture(t, uv);\n' > "$tmp/t/resources/g.fs"
run "R6-: texture() is the core name -> pass" 0 ''
mkrepo; printf 'out vec4 finalColor; // not a varying\n' > "$tmp/t/resources/g.fs"
run "R6-: the legacy word only in a comment -> pass" 0 ''
mkrepo; printf 'float myvarying;\n' > "$tmp/t/resources/g.fs"
run "R6-: myvarying is not the word varying -> pass" 0 ''
mkrepo; printf 'float attributes;\n' > "$tmp/t/resources/g.fs"
run "R6-: attributes is not the word attribute -> pass" 0 ''

# 7 a legacy name inside a multi-line block comment
mkrepo; printf '/* a note\n   vec4 c = texture2D(t, uv);\n   and gl_FragColor = x;\n*/\n' > "$tmp/t/resources/h.fs"
run "block comment: legacy names inside /* ... */ -> pass" 0 ''

# 8 a hit that is already in BASE is a warning, not an error
mkrepo; printf 'uniform sampler2D shadowMapNear;\n' > "$tmp/t/resources/a.fs"
git -C "$tmp/t" add -A
BASE=$(git -C "$tmp/t" -c user.email=t@t -c user.name=t commit -qm "planted in base" && git -C "$tmp/t" rev-parse HEAD)
lint "$BASE" > "$tmp/out.txt" 2>&1; rc=$?
if [ $rc -eq 0 ] && grep -q '::warning' "$tmp/out.txt" && ! grep -q '::error' "$tmp/out.txt"; then echo "ok   hit in BASE -> warning"
else echo "FAIL hit in BASE -> warning: exit $rc"; sed 's/^/     /' "$tmp/out.txt"; fail=1; fi

# 9 no BASE at all: every hit is a warning
mkrepo; printf 'uniform sampler2D shadowMapNear;\n' > "$tmp/t/resources/a.fs"
run "no BASE: a planted hit is a warning" 0 '::warning' nobase

# 10 the summary line is the last line of every run
mkrepo; printf 'uniform sampler2D shadowMapNear;\n' > "$tmp/t/resources/a.fs"
lint "$BASE" > "$tmp/out.txt" 2>&1
if tail -n 1 "$tmp/out.txt" | grep -Eq '^shader_lint: [0-9]+ hits \([0-9]+ errors\) in [0-9]+ files$'; then echo "ok   summary line"
else echo "FAIL summary line: /$(tail -n 1 "$tmp/out.txt")/"; sed 's/^/     /' "$tmp/out.txt"; fail=1; fi

# 11 the real checkout has no violations
bash "$root/tools/ci/shader_lint.sh" > "$tmp/real.txt" 2>&1 && echo "ok   this checkout's shaders are clean" \
    || { echo "FAIL this checkout's shaders have violations"; sed 's/^/     /' "$tmp/real.txt"; fail=1; }
exit $fail
