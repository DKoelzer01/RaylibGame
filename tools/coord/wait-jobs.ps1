# tools/coord/wait-jobs.ps1: background waiter for code_worker jobs and delegate tasks (#3584, fix 2).
# Origin: deweyserver Infra, Z:\claude-media\hooks\wait-jobs\wait-jobs.ps1 (2026-12-09), copied unchanged below this header.
# Run it with the Bash tool, run_in_background: true, as: powershell -NoProfile -ExecutionPolicy Bypass -File tools/coord/wait-jobs.ps1 -Jobs <id>,<id> -Delegates <name>
# (-ExecutionPolicy Bypass is required on Windows). Exit 0 all done, 2 still pending after -MaxMinutes (start it again), 3 MCP unreachable.
# Subagents run it in the foreground with -MaxMinutes 9 and a 600000 ms tool timeout, repeating until exit 0.
# wait-jobs.ps1: wait for deweyserver code_worker jobs and delegate tasks WITHOUT model turns (deweyserver, 2026-12-09).
# A coordinator runs it as a Claude Code BACKGROUND command; Claude Code wakes the session when it exits, so waiting
# costs no tokens (the harness-post follow-up: it replaces repeated code_worker_wait / delegate_wait calls).
#
#   powershell -NoProfile -File <this> -Jobs 20261209-...-ab12,20261209-...-cd34 -Delegates buildgen-e9-3244
#   (Bash tool with run_in_background: true; then end the turn or do other work: the session is notified on exit)
#
# It calls code_worker_wait / delegate_wait with minutes=0 (the server holds each call up to 1 minute; minutes=0 marks
# these calls in the audit log as the waiter's, not a model's) until everything listed has finished, then prints one
# line per job / task and exits 0. Exit 2 after -MaxMinutes (default 180) with what is still pending; exit 3 if the MCP
# stays unreachable for 10 minutes. Token: as delegate-stop-guard.ps1 (env, token file, or %USERPROFILE%\.claude.json).
param(
    [string[]]$Jobs = @(),
    [string[]]$Delegates = @(),
    [int]$MaxMinutes = 180,
    [string]$Url = 'https://mcp.tail68a71f.ts.net/mcp'
)
$ErrorActionPreference = 'Stop'
# "a,b" passed as one argument (Git Bash) -> split
$Jobs = @($Jobs | ForEach-Object { $_ -split '[,\s]+' } | Where-Object { $_ })
$Delegates = @($Delegates | ForEach-Object { $_ -split '[,\s]+' } | Where-Object { $_ })
if (-not $Jobs.Count -and -not $Delegates.Count) { Write-Output 'wait-jobs: nothing to wait for (-Jobs and/or -Delegates)'; exit 1 }

$tok = $env:DEWEYSERVER_MCP_TOKEN
if (-not $tok -and $env:DEWEYSERVER_MCP_TOKEN_FILE -and (Test-Path -LiteralPath $env:DEWEYSERVER_MCP_TOKEN_FILE)) {
    $tok = (Get-Content -LiteralPath $env:DEWEYSERVER_MCP_TOKEN_FILE -TotalCount 1).Trim()
}
if (-not $tok) {
    $cj = Join-Path $env:USERPROFILE '.claude.json'
    if (Test-Path -LiteralPath $cj) {
        $c = Get-Content -LiteralPath $cj -Raw | ConvertFrom-Json
        $servers = @()
        if ($c.mcpServers -and $c.mcpServers.deweyserver) { $servers += $c.mcpServers.deweyserver }
        if ($c.projects) { foreach ($p in $c.projects.PSObject.Properties) {
            if ($p.Value.mcpServers -and $p.Value.mcpServers.deweyserver) { $servers += $p.Value.mcpServers.deweyserver } } }
        foreach ($s in $servers) {
            $h = $s.headers
            if ($h -and $h.Authorization -and "$($h.Authorization)" -match '^Bearer\s+(\S+)') { $tok = $Matches[1]; break }
        }
    }
}
if (-not $tok) { Write-Output 'wait-jobs: no deweyserver MCP token found (DEWEYSERVER_MCP_TOKEN or .claude.json)'; exit 3 }
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
$headers = @{ Authorization = "Bearer $tok"; Accept = 'application/json, text/event-stream'; 'MCP-Protocol-Version' = '2025-06-18' }

function Call-Tool([string]$name, [hashtable]$arguments) {
    $body = @{ jsonrpc = '2.0'; id = 1; method = 'tools/call'; params = @{ name = $name; arguments = $arguments } } |
        ConvertTo-Json -Depth 6 -Compress
    $resp = Invoke-RestMethod -Uri $Url -Method Post -Body $body -ContentType 'application/json' -Headers $headers -TimeoutSec 100
    if ($resp -is [string]) {   # an event stream: the last data line that carries the result
        $line = ($resp -split "`n" | Where-Object { $_ -like 'data:*result*' } | Select-Object -Last 1)
        $resp = $line.Substring(5) | ConvertFrom-Json
    }
    $text = ($resp.result.content | Where-Object { $_.type -eq 'text' } | Select-Object -First 1).text
    if ($resp.result.isError) { throw "$name`: $text" }
    if ($resp.result.structuredContent) { return $resp.result.structuredContent }
    return ($text | ConvertFrom-Json)
}

$t0 = Get-Date; $lastOk = Get-Date
$jobOut = @{}; $taskOut = @{}
$jobsLeft = $Jobs; $tasksLeft = $Delegates
while ($true) {
    try {
        if ($jobsLeft.Count) {
            $r = Call-Tool 'code_worker_wait' @{ jobs = $jobsLeft; minutes = 0 }
            foreach ($p in $r.jobs.PSObject.Properties) {
                $st = "$($p.Value)"
                if ($st -and $st -notin @('queued', 'running', 'planning')) { $jobOut[$p.Name] = $st }
            }
            $jobsLeft = @($jobsLeft | Where-Object { -not $jobOut.ContainsKey($_) })
        } elseif ($tasksLeft.Count) {
            $r = Call-Tool 'delegate_wait' @{ names = $tasksLeft; minutes = 0 }
            foreach ($p in $r.tasks.PSObject.Properties) {
                $st = if ($p.Value.state) { "$($p.Value.state)" } else { "$($p.Value)" }
                if ($st -notin @('queued', 'starting', 'running')) { $taskOut[$p.Name] = $st }
            }
            $tasksLeft = @($tasksLeft | Where-Object { -not $taskOut.ContainsKey($_) })
        }
        $lastOk = Get-Date
    } catch {
        if (((Get-Date) - $lastOk).TotalMinutes -ge 10) {
            Write-Output "wait-jobs: MCP unreachable for 10 min ($($_.Exception.Message)); still pending: jobs $($jobsLeft -join ', ') delegates $($tasksLeft -join ', ')"
            exit 3
        }
        Start-Sleep -Seconds 30
    }
    if (-not $jobsLeft.Count -and -not $tasksLeft.Count) { break }
    if (((Get-Date) - $t0).TotalMinutes -ge $MaxMinutes) {
        Write-Output "wait-jobs: $MaxMinutes min passed; still pending: jobs $($jobsLeft -join ', ') delegates $($tasksLeft -join ', ')"
        exit 2
    }
}
$mins = [int]((Get-Date) - $t0).TotalMinutes
Write-Output "wait-jobs: all finished after $mins min."
foreach ($k in $Jobs) { Write-Output "  job $k`: $($jobOut[$k]) (next: code_worker_status)" }
foreach ($k in $Delegates) { Write-Output "  delegate $k`: $($taskOut[$k]) (next: delegate_report)" }
exit 0
