# Tests for edit-guard-classify.ps1 and edit-guard.ps1 (#3612). Run: powershell -NoProfile -ExecutionPolicy Bypass -File .claude/hooks/edit-guard.tests.ps1
# Prints "N/N passed"; exit code = number of failures.
. (Join-Path $PSScriptRoot 'edit-guard-classify.ps1')
$hook = Join-Path $PSScriptRoot 'edit-guard.ps1'
$script:n = 0; $script:fail = 0
function Check([string]$name, $got, $want) {
    $script:n++
    if ($got -eq $want) { return }
    $script:fail++; Write-Host "FAIL $name (got '$got', want '$want')"
}
foreach ($c in @(@('src/x.cpp', 'src'), @('tests/scenarios/a.cpp', 'tests'), @('resources/data/x.txt', 'resources'), @('tools/ci/x.sh', 'tools'),
        @('docs/x.md', ''), @('build/manual-edit.txt', ''), @('../src/x.cpp', ''), @('src', ''))) {
    Check "top $($c[0])" (Get-GuardTop $c[0]) $c[1]
}
foreach ($k in 'failed-twice', 'visual-loop', 'big-refactor', 'protocol-save', 'server-down', 'one-line', 'hook-tests', 'merge-join') { Check "kw $k" (Test-EditGuardException $k) $true }
Check 'kw because-i-want' (Test-EditGuardException 'because-i-want') $false
Check 'kw empty' (Test-EditGuardException '') $false
Check 'claude-only one second before' (Test-EditGuardException 'claude-only' 1798131599) $true
Check 'claude-only at end' (Test-EditGuardException 'claude-only' 1798131600) $false
Check 'claude-only after' (Test-EditGuardException 'claude-only' 1798131601) $false
Check 'no marker before end' (Test-EditGuardException '' 1798131599) $false

$tmp = Join-Path ([IO.Path]::GetTempPath()) ("edit-guard-" + [Guid]::NewGuid().ToString('N').Substring(0, 8))
$root = Join-Path $tmp 'repo'; $loose = Join-Path $tmp 'loose'; $other = Join-Path $tmp 'other'
New-Item -ItemType Directory -Force "$root/.git", "$root/src/space", "$root/docs/notes", "$root/build", "$other/.git", "$other/src", $loose | Out-Null
$env:RAYLIBGAME_HOOK_RUNNER = '1'
function Run([string]$p) {
    $j = (@{ cwd = $root; tool_input = @{ file_path = $p } } | ConvertTo-Json -Compress)
    $j | & powershell -NoProfile -ExecutionPolicy Bypass -File $hook 2>$null | Out-Null
    return $LASTEXITCODE
}
try {
    Set-Content "$root/docs/notes/code-worker.md" 'x'
    Check 'docs allowed' (Run "$root/docs/a.md") 0
    Check 'src refused' (Run "$root/src/x.cpp") 2
    Set-Content "$root/build/manual-edit.txt" 'manual edit: failed-twice, job X failed twice'
    Check 'src allowed with marker' (Run "$root/src/x.cpp") 0
    Set-Content "$root/build/manual-edit.txt" 'random'
    Check 'src refused with bad marker' (Run "$root/src/x.cpp") 2
    Check 'outside any repo allowed' (Run "$loose/src/x.cpp") 0
    Check 'non-RaylibGame repo with src allowed' (Run "$other/src/x.cpp") 0
    Remove-Item "$root/build/manual-edit.txt"
    Set-Content "$root/build/manual-edit.txt" 'manual edit: hook-tests, PC-only hook tests'
    Check 'src allowed with hook-tests marker' (Run "$root/src/x.cpp") 0
    Remove-Item "$root/build/manual-edit.txt"
    Check 'RaylibGame root detected' (Test-RaylibGameRoot $root) $true
    Check 'other root not RaylibGame' (Test-RaylibGameRoot $other) $false
    $env:RAYLIBGAME_EDIT_GUARD = '0'
    Check 'off switch' (Run "$root/src/x.cpp") 0
} finally {
    Remove-Item Env:RAYLIBGAME_HOOK_RUNNER, Env:RAYLIBGAME_EDIT_GUARD -ErrorAction SilentlyContinue
    Remove-Item -Recurse -Force $tmp -ErrorAction SilentlyContinue
}
Write-Host "$($script:n - $script:fail)/$($script:n) passed"
exit $script:fail
