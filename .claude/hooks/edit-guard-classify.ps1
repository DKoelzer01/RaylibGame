# Pure functions for edit-guard.ps1 (#3612).
# Test-RaylibGameRoot: $true when the checkout root has src/space and docs/notes/code-worker.md (any other repo is not guarded).
# Get-GuardTop: the guarded top-level folder ('src', 'tests', 'resources', 'tools') a repo-relative path is under, else ''.
# Test-EditGuardException: $true when a build/manual-edit.txt first line names a docs/notes/code-worker.md exception keyword.
function Get-GuardTop([string]$RelPath) {
    if (-not $RelPath) { return '' }
    $p = ($RelPath -replace '\\', '/').TrimStart('/')
    $first = ($p -split '/')[0]
    foreach ($t in 'src', 'tests', 'resources', 'tools') {
        if ($first -ieq $t -and $p.Contains('/')) { return $t }
    }
    return ''
}
# claude-only is valid only while $Now (epoch seconds) is before Thu 2026-12-24 11:00 CST (1798131600).
function Test-EditGuardException([string]$MarkerLine, [long]$Now = [DateTimeOffset]::UtcNow.ToUnixTimeSeconds()) {
    if (-not $MarkerLine) { return $false }
    foreach ($k in 'failed-twice', 'visual-loop', 'big-refactor', 'protocol-save', 'server-down', 'one-line', 'hook-tests', 'merge-join') {
        if ($MarkerLine.ToLowerInvariant().Contains($k)) { return $true }
    }
    return ($MarkerLine.ToLowerInvariant().Contains('claude-only') -and $Now -lt 1798131600)
}
function Test-RaylibGameRoot([string]$Root) {
    if (-not $Root) { return $false }
    return ((Test-Path -LiteralPath (Join-Path $Root 'src/space') -PathType Container) -and (Test-Path -LiteralPath (Join-Path $Root 'docs/notes/code-worker.md') -PathType Leaf))
}
