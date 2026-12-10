# (#1911) SessionStart hook: a session started in a checkout on an old branch loads that branch's CLAUDE.md and misses the
# rules added on staging since. Compare the cwd's CLAUDE.md with origin/staging's (the local ref, no fetch: it must be fast,
# and the refs are shared by every worktree, which other sessions fetch all day).
#   same as staging                     -> print nothing
#   an older staging version (#3525: printing all of staging's CLAUDE.md, 28 KB, doubled the rules in context):
#     the change is small               -> the lines that changed (a -U0 diff of at most $maxDiff characters)
#     large, the work tree is clean     -> a short note: how far behind, merge staging, then Read CLAUDE.md
#     large, uncommitted changes        -> staging's CLAUDE.md in full (the checkout can't simply move)
#   neither (the branch edited it)      -> one line: it differs, and how to see the diff
# A SessionStart hook's stdout becomes context. Tests: powershell -NoProfile -File .claude/hooks/startup-hooks.tests.ps1
$ErrorActionPreference = 'SilentlyContinue'

# The decision, pure: 'none', 'differs', 'diff', 'short' or 'full'.
function Get-FreshPlan([bool]$same, [bool]$oldStaging, [int]$diffChars, [bool]$dirty, [int]$maxDiff = 3000) {
    if ($same) { return 'none' }
    if (-not $oldStaging) { return 'differs' }
    if ($diffChars -gt 0 -and $diffChars -le $maxDiff) { return 'diff' }
    if ($dirty) { return 'full' }
    return 'short'
}

# the tests dot-source this file for the decision
if ($MyInvocation.InvocationName -eq '.') { return }

try {
    $cwd = $null
    try { $cwd = ([Console]::In.ReadToEnd() | ConvertFrom-Json).cwd } catch {}
    if (-not $cwd) { $cwd = (Get-Location).Path }
    $root = git -C $cwd rev-parse --show-toplevel 2>$null
    if (-not $root) { exit 0 }
    $f = Join-Path $root 'CLAUDE.md'
    if (-not (Test-Path $f)) { exit 0 }
    $ref = 'origin/staging'
    $want = git -C $root rev-parse --verify -q "${ref}:CLAUDE.md" 2>$null
    if (-not $want) { exit 0 }
    # hash-object applies the checkout filters (CRLF), so this is the blob the file would commit as
    $have = git -C $root hash-object -- $f 2>$null
    if (-not $have -or $have -eq $want) { exit 0 }
    # Blobs CLAUDE.md had on staging: "--raw" lines read ":100644 100644 <old> <new> M<TAB>CLAUDE.md" (full hashes with --no-abbrev).
    $old = @{}
    foreach ($line in (git -C $root log -200 --format= --raw --no-abbrev $ref -- CLAUDE.md 2>$null)) {
        $p = $line -split '\s+'
        if ($p.Count -ge 4) { $old[$p[2]] = 1; $old[$p[3]] = 1 }
    }
    $branch = git -C $root rev-parse --abbrev-ref HEAD 2>$null
    $isOld = $old.ContainsKey($have)
    $diff = ''
    $dirty = $false
    if ($isOld) {
        # the changed lines only, without git's four header lines
        $diff = (@(git -C $root diff -U0 $have $want 2>$null) | Select-Object -Skip 4) -join "`n"
        $dirty = [bool](git -C $root status --porcelain --untracked-files=no 2>$null)
    }
    $behind = git -C $root rev-list --count "HEAD..$ref" 2>$null
    $far = if ($behind) { "$behind commits behind $ref" } else { "behind $ref" }
    switch (Get-FreshPlan $false $isOld $diff.Length $dirty) {
        'differs' {
            Write-Output "NOTE (#1911): this checkout's CLAUDE.md ('$branch') differs from ${ref}'s (edited on this branch, or $ref is older). See: git diff $ref -- CLAUDE.md"
        }
        'diff' {
            Write-Output "NOTE (#1911): the CLAUDE.md loaded above is an OLD version (this checkout, '$branch', is $far). These lines changed on $ref and supersede it ('-' is the old text, '+' the current):"
            Write-Output ''
            Write-Output $diff
        }
        'short' {
            Write-Output "NOTE (#1911, #3525): the CLAUDE.md loaded above is an OLD version: this checkout ('$branch') is $far and the rules changed a lot since. Before any work: run 'git merge $ref' (or start the task's branch from $ref), then Read CLAUDE.md in full. That file is the rules in force, not the copy loaded above."
        }
        'full' {
            $text = (git -C $root show "${ref}:CLAUDE.md" 2>$null) -join "`n"
            Write-Output "NOTE (#1911): the CLAUDE.md loaded above is an OLD version (this checkout, '$branch', is $far and has uncommitted changes). $ref's CLAUDE.md below is current and supersedes it where they differ:"
            Write-Output ''
            Write-Output $text
        }
    }
} catch {}
exit 0
