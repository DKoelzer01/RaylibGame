# Tests for the lookup gate's classifier in lookup-hint.ps1 (#2266). Run: powershell -NoProfile -File .claude/hooks/lookup-gate.tests.ps1
# 'read' = a source read (the gate denies it unless the files are the branch's own), 'whole' = a search of the whole
# checkout (always denied), '' = not a source read. Exit code = number of failures.
. (Join-Path $PSScriptRoot 'lookup-hint.ps1')

$repo = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$nl = "`n"
$cases = @(
    # --- shell reads that name source (must be caught, also after a pipe, xargs or -exec)
    @('read',  'Bash', 'grep -n "simSpeed" src/engine/factory.cpp | head -8'),
    @('read',  'Bash', 'cd /c/Users/dewey/RaylibGame-c9log; grep -n "gPrewarmStarted" src/engine/gpucompute.cpp'),
    @('read',  'Bash', 'cd x && grep -n "^sand " resources/data/items.txt | cut -c1-60'),
    @('read',  'Bash', 'sed -n 1,20p tests/scenarios/factory_assembler_pick.cpp | grep include'),
    @('read',  'Bash', 'cat src/engine/voxel.cpp'),
    @('read',  'Bash', 'ls src/engine/*.cpp | xargs grep -l Foo'),
    @('read',  'Bash', 'find src -name "*.cpp" -exec grep -l Foo {} +'),
    @('read',  'Bash', 'git show origin/staging:src/engine/voxel.cpp | head -50'),
    @('read',  'Bash', 'awk "/Foo/" src/engine/factory.cpp'),
    @('read',  'Bash', 'perl -ne "print if /x/" src/engine/factory.cpp'),
    @('read',  'Bash', 'git log -p -- src/engine/factory.cpp | tail -40'),
    @('read',  'Bash', 'echo start; cat C:/Users/dewey/RaylibGame/src/engine/factory.cpp'),
    @('read',  'PowerShell', 'Get-ChildItem -Recurse src | Select-String "Foo"'),
    @('read',  'PowerShell', 'Get-Content src\engine\factory.cpp -TotalCount 40'),
    @('read',  'PowerShell', 'sls Foo .\src\engine\*.cpp'),
    @('read',  'Grep', @{ pattern = 'Foo'; path = 'src/engine' }),
    @('read',  'Grep', @{ pattern = 'Foo'; type = 'cpp' }),
    # --- whole-checkout searches without naming source
    @('whole', 'Bash', 'rg Foo'),
    @('whole', 'Bash', 'grep -rn Foo .'),
    @('whole', 'Bash', 'git grep -n Foo'),
    @('whole', 'Bash', 'find . -name "*.cpp" | xargs grep Foo'),
    @('whole', 'Bash', "cd $repo && rg -n Foo"),
    @('whole', 'PowerShell', 'Get-ChildItem -Recurse -Filter *.cpp | Select-String Foo'),
    @('whole', 'Grep', @{ pattern = 'Foo' }),
    @('whole', 'Grep', @{ pattern = 'Foo'; path = $repo }),
    @('whole', 'Grep', @{ pattern = 'Foo'; glob = '*.txt' }),
    # --- not source reads (must stay allowed)
    @('',      'Bash', 'git add src/engine/factory.cpp tests/scenarios/x.cpp && git commit -q -m "x" && git push -q origin b 2>&1 | grep -v "^remote:" | tail -1'),
    @('',      'Bash', "sed -i 's/`$/\r/' tests/scenarios/factory_gem_byproduct.cpp"),
    @('',      'Bash', 'perl -pi -e "s/a/b/" src/engine/factory.cpp'),
    @('',      'Bash', "cat > build/pr.md <<'EOF'${nl}Fixes #1. grep src/engine/factory.cpp shows head and tail${nl}cat src/x.cpp${nl}EOF${nl}gh pr create --body-file build/pr.md"),
    @('',      'Bash', 'gh issue create --title "grep src/ is refused" --body "cat src/engine/x.cpp"'),
    @('',      'Bash', 'git diff --stat origin/staging..HEAD | tail -2'),
    @('',      'Bash', 'git log --oneline -- src/engine/factory.cpp | head -5'),
    @('',      'Bash', 'cmake --build build/check -j 4 2>&1 | grep -E "error|warning" | head'),
    @('',      'Bash', 'rg -n FAIL tools/ci'),
    @('',      'Bash', 'grep -rn Foo tools docs'),
    @('',      'Bash', 'find . -name "*.log"'),
    @('',      'Bash', 'ls -la src/engine'),
    @('',      'Bash', 'tools/quiet.sh -- tools/sandbox.sh "`$TESTS --gtest_brief=1"'),
    @('',      'Bash', 'git status --short | head -30'),
    @('',      'PowerShell', 'Get-ChildItem -Recurse tools\ci | Select-String FAIL'),
    @('',      'Grep', @{ pattern = 'Foo'; path = 'build/logs' }),
    @('',      'Grep', @{ pattern = 'Foo'; glob = '*.md' }),
    @('',      'Grep', @{ pattern = 'Foo'; glob = 'tools/**' })
)

$fail = 0
foreach ($k in $cases) {
    $want, $tool, $arg = $k
    $in = if ($arg -is [hashtable]) { [pscustomobject]$arg } else { [pscustomobject]@{ command = $arg } }
    $r = Get-SourceRead $tool $in $repo
    $got = if ($null -eq $r) { '' } elseif ($r.whole) { 'whole' } else { 'read' }
    if ($got -ne $want) {
        $fail++
        $shown = if ($arg -is [hashtable]) { ($arg.GetEnumerator() | ForEach-Object { "$($_.Key)=$($_.Value)" }) -join ' ' } else { $arg }
        Write-Output "FAIL want '$want' got '$got': [$tool] $shown"
    }
}
# --- (#3523) the text a deny line logs: one line, printable ASCII, at most 200 characters
$logCases = @(
    @('grep -rn Foo src/engine', 'Bash', 'grep -rn Foo src/engine'),
    @('cat a | grep b', 'Bash', "cat a |$nl  grep`tb  "),
    @(('x' * 200), 'Bash', ('x' * 450)),
    @('echo ? src/a.cpp', 'Bash', "echo $([char]0x2014) src/a.cpp"),
    @('pattern=Foo path=src/engine glob= type=cpp', 'Grep', @{ pattern = 'Foo'; path = 'src/engine'; type = 'cpp' }),
    @('', 'Bash', '')
)
foreach ($k in $logCases) {
    $want, $tool, $arg = $k
    $in = if ($arg -is [hashtable]) { [pscustomobject]$arg } else { [pscustomobject]@{ command = $arg } }
    $got = Get-DenyLogText $tool $in
    if ($got -cne $want) { $fail++; Write-Output "FAIL deny log text: want '$want' got '$got'" }
}
# --- (#3527) the deny reason: lookups on staging, ladder and develop; read your own tree on a feature branch
$reasonCases = @(
    @('staging', 'code_grep\(pattern', 'refuses a feature branch'),
    @('develop', 'code_grep\(pattern', 'refuses a feature branch'),
    @('ladder', 'code_find\(symbol\)', 'refuses a feature branch'),
    @('fix/some-branch', 'refuses a feature branch', 'code_find\(symbol\)'),
    @('HEAD', 'refuses a feature branch', 'code_find\(symbol\)'),
    @('', 'Read with offset/limit', 'select:mcp__deweyserver')
)
foreach ($k in $reasonCases) {
    $b, $must, $mustNot = $k
    $r = Get-DenyReason $b
    if ($r -notmatch $must -or $r -match $mustNot) { $fail++; Write-Output "FAIL deny reason for branch '$b'" }
}
$total = $cases.Count + $logCases.Count + $reasonCases.Count
Write-Output "$($total - $fail)/$total passed"
exit $fail
