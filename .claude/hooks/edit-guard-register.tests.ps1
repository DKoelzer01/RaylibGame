# Tests that edit-guard is registered by the user-level installer (#3612). Run: powershell -NoProfile -ExecutionPolicy Bypass -File .claude/hooks/edit-guard-register.tests.ps1
# Prints "N/N passed"; exit code = number of failures. Also checks the project .claude/settings.json entries (user OK 2026-12-10).
$repo = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$script:n = 0; $script:fail = 0
function Check([string]$name, [bool]$ok) { $script:n++; if (-not $ok) { $script:fail++; Write-Host "FAIL $name" } }
$tmp = Join-Path ([IO.Path]::GetTempPath()) ("edit-guard-reg-" + [Guid]::NewGuid().ToString('N').Substring(0, 8))
$home2 = Join-Path $tmp 'home'; $t = Join-Path $tmp 'tools'
New-Item -ItemType Directory -Force "$home2/.claude", $t | Out-Null
$old = $env:USERPROFILE
try {
    Copy-Item (Join-Path $repo 'tools/hooks/run-current.ps1'), (Join-Path $repo 'tools/hooks/install-user-hooks.ps1') $t
    Set-Content "$home2/.claude/settings.json" '{}'
    $env:USERPROFILE = $home2
    & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $t 'install-user-hooks.ps1') | Out-Null
    $j = Get-Content "$home2/.claude/settings.json" -Raw | ConvertFrom-Json
    $e = @($j.hooks.PreToolUse | Where-Object { $_.matcher -eq 'Edit|Write|MultiEdit|NotebookEdit' -and ($_.hooks.command -join ' ') -match 'edit-guard' })
    Check 'installer registers edit-guard' ($e.Count -eq 1)
    $s = @($j.hooks.SubagentStart | Where-Object { ($_.hooks.command -join ' ') -match 'claude-md-fresh' })
    Check 'installer registers claude-md-fresh for SubagentStart' ($s.Count -eq 1)
} finally {
    $env:USERPROFILE = $old
    Remove-Item -Recurse -Force $tmp -ErrorAction SilentlyContinue
}
$ps = Get-Content (Join-Path $repo '.claude/settings.json') -Raw | ConvertFrom-Json
$pe = @($ps.hooks.PreToolUse | Where-Object { $_.matcher -eq 'Edit|Write|MultiEdit|NotebookEdit' -and ($_.hooks.command -join ' ') -match 'edit-guard' })
Check 'project settings registers edit-guard' ($pe.Count -eq 1)
$ss = @($ps.hooks.SubagentStart | Where-Object { ($_.hooks.command -join ' ') -match 'claude-md-fresh' })
Check 'project settings registers claude-md-fresh for SubagentStart' ($ss.Count -eq 1)
Write-Host "$($script:n - $script:fail)/$($script:n) passed"
exit $script:fail
