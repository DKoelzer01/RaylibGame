# (#3612) PreToolUse (Edit|Write|MultiEdit|NotebookEdit): the code_worker rule as a hook. A manual edit under src/, tests/,
# resources/ or tools/ of a checkout is refused unless build/manual-edit.txt (gitignored) names an exception from
# docs/notes/code-worker.md on its first line: failed-twice, visual-loop, big-refactor, protocol-save, server-down, one-line, hook-tests, merge-join,
# or claude-only (only before Thu 2026-12-24 11:00 CST).
# Fail open: any error exits 0. Off switch: RAYLIBGAME_EDIT_GUARD=0. Stands down while the user-level runner is installed and
# this is the project copy (like lookup-hint.ps1). Pure functions: edit-guard-classify.ps1; tests: edit-guard.tests.ps1.
$ErrorActionPreference = 'SilentlyContinue'
try {
    if ($env:RAYLIBGAME_EDIT_GUARD -eq '0') { exit 0 }
    if (-not $env:RAYLIBGAME_HOOK_RUNNER -and (Test-Path (Join-Path $env:USERPROFILE '.claude\hooks\rg-run-current.ps1'))) { exit 0 }
    . (Join-Path $PSScriptRoot 'edit-guard-classify.ps1')
    $in = [Console]::In.ReadToEnd() | ConvertFrom-Json
    $cwd = $in.cwd
    if (-not $cwd) { $cwd = $env:CLAUDE_PROJECT_DIR }
    if (-not $cwd) { $cwd = (Get-Location).Path }
    $p = $in.tool_input.file_path
    if (-not $p) { $p = $in.tool_input.notebook_path }
    if (-not $p) { exit 0 }
    if (-not [IO.Path]::IsPathRooted($p)) { $p = Join-Path $cwd $p }
    $p = [IO.Path]::GetFullPath($p)
    $root = $null
    $d = Split-Path $p -Parent
    while ($d) {
        if (Test-Path -LiteralPath (Join-Path $d '.git')) { $root = $d; break }
        $d = Split-Path $d -Parent
    }
    if (-not $root) { exit 0 }
    $rootFull = [IO.Path]::GetFullPath($root).TrimEnd('\', '/')
    if (-not $p.StartsWith($rootFull + [IO.Path]::DirectorySeparatorChar, [StringComparison]::OrdinalIgnoreCase)) { exit 0 }
    $rel = $p.Substring($rootFull.Length + 1)
    if (-not (Test-RaylibGameRoot $root)) { exit 0 }
    if (-not (Get-GuardTop $rel)) { exit 0 }
    $m = Join-Path $root 'build/manual-edit.txt'
    if (Test-Path -LiteralPath $m) {
        $line = Get-Content -LiteralPath $m -TotalCount 1
        if (Test-EditGuardException ([string]$line)) { exit 0 }
    }
    [Console]::Error.WriteLine('edit-guard: manual edits to src/, tests/, resources/, tools/ need a declared exception (docs/notes/code-worker.md). Declare it: write build/manual-edit.txt in the checkout; its first line names one of: failed-twice, visual-loop, big-refactor, protocol-save, server-down, one-line, hook-tests, merge-join, claude-only (until Thu 2026-12-24 11:00 CST). The PR body must repeat it: "manual edit: <file>, <why code_worker couldn''t>". Off: RAYLIBGAME_EDIT_GUARD=0.')
    exit 2
} catch { exit 0 }
