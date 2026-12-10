# Pure functions for edit-guard.ps1 (#3612).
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
function Test-EditGuardException([string]$MarkerLine) {
    if (-not $MarkerLine) { return $false }
    foreach ($k in 'failed-twice', 'visual-loop', 'big-refactor', 'protocol-save', 'server-down', 'one-line') {
        if ($MarkerLine.ToLowerInvariant().Contains($k)) { return $true }
    }
    return $false
}
