# Installs the RaylibGame guard hooks at user level (#2951): every session, in any checkout however stale, runs the
# hooks of origin/staging through ~/.claude/hooks/rg-run-current.ps1 (tools/hooks/run-current.ps1).
#   powershell -NoProfile -File tools/hooks/install-user-hooks.ps1 [-Uninstall]
# Idempotent: entries whose command names rg-run-current.ps1 are replaced. Settings are backed up first
# (~/.claude/settings.json.bak-<date>). The project hooks (stop-guard, machine-guard) stand down while the runner is
# installed (they check RAYLIBGAME_HOOK_RUNNER), so each runs once per call. The lookup gate (lookup-hint) is registered
# the same way; delete the old hand copy ~/.claude/hooks/rg-lookup-gate.ps1 and its settings entries afterwards (#3584).
param([switch]$Uninstall)
$ErrorActionPreference = 'Stop'
$dst = Join-Path $env:USERPROFILE '.claude\hooks\rg-run-current.ps1'
$settings = Join-Path $env:USERPROFILE '.claude\settings.json'
New-Item -ItemType Directory -Force (Split-Path $dst) | Out-Null
if ($Uninstall) { Remove-Item $dst -ErrorAction SilentlyContinue } else { Copy-Item (Join-Path $PSScriptRoot 'run-current.ps1') $dst -Force }

$j = Get-Content $settings -Raw | ConvertFrom-Json
Copy-Item $settings "$settings.bak-$(Get-Date -Format yyyy-MM-dd-HHmm)"
if (-not $j.hooks) { $j | Add-Member -NotePropertyName hooks -NotePropertyValue ([pscustomobject]@{}) }

function New-Entry([string]$matcher, [string]$hook, [int]$timeout) {
    $cmd = "`$f = Join-Path `$env:USERPROFILE '.claude/hooks/rg-run-current.ps1'; if (Test-Path `$f) { & `$f $hook; exit `$LASTEXITCODE }"
    $e = [ordered]@{}
    if ($matcher) { $e.matcher = $matcher }
    $e.hooks = @([ordered]@{ type = 'command'; shell = 'powershell'; command = $cmd; timeout = $timeout })
    return [pscustomobject]$e
}
$want = @{
    Stop         = @(New-Entry '' 'stop-guard' 10)
    PreToolUse   = @((New-Entry 'Bash|PowerShell' 'machine-guard' 30), (New-Entry 'Bash|PowerShell|Grep' 'lookup-hint' 10), (New-Entry 'Edit|Write|MultiEdit|NotebookEdit' 'edit-guard' 10))
    # (#3612) every subagent gets staging's CLAUDE.md when its checkout's copy is stale (context only)
    SubagentStart = @(New-Entry '' 'claude-md-fresh' 15)
    SessionStart = @(New-Entry 'startup|resume|clear' 'session-queue' 10)
    # the lookup gate's miss telemetry (it logs an empty or failed lookup; it opens nothing)
    PostToolUse  = @(New-Entry 'mcp__deweyserver__code_(find|grep|outline|refs|body|search)' 'lookup-hint' 10)
    PostToolUseFailure = @(New-Entry 'mcp__deweyserver__code_(find|grep|outline|refs|body|search)' 'lookup-hint' 10)
}
foreach ($ev in $want.Keys) {
    $old = @()
    if ($j.hooks.PSObject.Properties[$ev]) {
        $old = @($j.hooks.$ev | Where-Object { -not (($_.hooks | ForEach-Object { $_.command }) -join ' ' -match 'rg-run-current') })
    }
    $new = if ($Uninstall) { $old } else { $old + $want[$ev] }
    if ($j.hooks.PSObject.Properties[$ev]) { $j.hooks.$ev = $new } else { $j.hooks | Add-Member -NotePropertyName $ev -NotePropertyValue $new }
}
[IO.File]::WriteAllText($settings, ($j | ConvertTo-Json -Depth 20), (New-Object Text.UTF8Encoding $false)) # no BOM
Write-Output ("{0} rg-run-current: Stop, PreToolUse(Bash|PowerShell: machine-guard; Bash|PowerShell|Grep: lookup-hint; Edit|Write|MultiEdit|NotebookEdit: edit-guard), SubagentStart (claude-md-fresh), PostToolUse and PostToolUseFailure(lookup tools: lookup-hint), SessionStart -> {1}" -f $(if ($Uninstall) { 'removed' } else { 'installed' }), $settings)
