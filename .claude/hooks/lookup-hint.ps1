# RaylibGame LOOKUP GATE (#2266) (#1958; the user 2026-11-27: "the lookup should require tool usage unless tool usage can't
# find it"; 2026-11-28: sessions kept grepping by hand, "this should be completely disallowed").
#
# PreToolUse (Bash, PowerShell, Grep): a call that searches or prints source files is refused. That is:
#   - a pipeline that names a path under src/, tests/ or resources/ and runs a reader anywhere in it (grep, rg, cat,
#     head, sed, awk, perl, Select-String, Get-Content, git show|grep|blame..., also after a pipe, xargs or find -exec);
#   - a recursive search of a checkout without naming source (rg x, grep -r x ., git grep x, Get-ChildItem -Recurse |
#     Select-String x, find . | xargs grep x);
#   - the Grep tool on source, or on a checkout's root without a non-source glob.
# Allowed: files this branch changed (the index holds staging/ladder/develop only; name them exactly), in-place edits
# (sed -i, perl -pi), any read while deweyserver is unreachable, and Read with offset/limit (a lookup gives the file and
# line). An empty lookup no longer opens reads (#2266: one empty code_grep opened 10 minutes, 48 reads in one session):
# the index covers the same tree a grep would, so a miss means a different lookup, not a grep.
# This file is the gate on PCs without the user-level copy ~/.claude/hooks/rg-lookup-gate.ps1; where that copy carries
# this version's marker it is the gate and this one stands down (one run per call). Older copies on other branches still
# run their own rules, but a deny from any hook wins.
# Off switch: RAYLIBGAME_LOOKUP_GATE=0. Decisions are logged to ~/.claude/lookup-gate.log (time, session, decision;
# a deny also has " | " and the first 200 characters of the denied command, #3523).
# Tests: powershell -NoProfile -File .claude/hooks/lookup-gate.tests.ps1
$ErrorActionPreference = 'SilentlyContinue'

function Test-RepoDir([string]$d) {
    if (-not $d) { return $false }
    $d = $d -replace '^/([a-zA-Z])/', '$1:/'
    return [bool](Test-Path -LiteralPath (Join-Path $d 'src/engine') -PathType Container)
}

# $null when the call reads no source; else @{ text = the text its source paths are taken from; whole = $true when it
# searches a whole checkout (no own-file exemption then) }
function Get-SourceRead([string]$tool, $in, [string]$cwd) {
    $srcRe = '\b(src|tests|resources)([/\\]|\s|$|"|\*)'
    if ($tool -eq 'Grep') {
        $path = [string]$in.path
        $glob = [string]$in.glob
        $where = "$path $glob"
        if (($where -match $srcRe) -or ([string]$in.type -in @('cpp', 'c', 'h', 'glsl'))) { return @{ text = $where; whole = $false; dir = $cwd } }
        $root = if ($path) { $path } else { $cwd }
        $nonSrc = ($glob -match '^(tools|docs|build|\.github|\.claude)[/\\]') -or ($glob -match '^(\*\*/)?\*\.(md|sh|ps1|py|yml|yaml|json|log|cmake)$')
        if ((Test-RepoDir $root) -and -not $nonSrc) { return @{ text = ''; whole = $true } }
        return $null
    }
    $cmd = [string]$in.command
    if (-not $cmd) { return $null }
    # heredoc bodies and quoted text are text (PR bodies, patterns, messages), not paths to read
    $c = [regex]::Replace($cmd, '(?s)<<-?\s*([''"]?)(\w+)\1([^\n]*)\n.*?\n[ \t]*\2[ \t]*(?=\r?\n|$)', '<<HEREDOC$3')
    $c = $c -replace "'[^']*'", "''" -replace '"[^"]*"', '""'
    # in-place edits print nothing
    $c = $c -creplace '(?<![\w-])(sed|perl)\s+(-\w+\s+)*-p?i\w*', 'EDIT'
    $reader = '(?<![\w./\\$@:-])(grep|egrep|fgrep|rg|ag|ack|cat|bat|head|tail|sed|awk|gawk|perl|less|more|nl|strings|od|xxd|cut|tac|(?i:select-string|get-content|sls|gc|type|findstr)|git\s+(grep|show|blame))(?![\w.\\/=:-])'
    $gitPatch = '(?<![\w-])git\s+log\b.*\s(-p|--patch|-L\S*)(\s|$)'
    $lister = '^\s*(ls|find|(?i:Get-ChildItem|gci|dir)|git\s+ls-files)(?![\w.-])'
    $searchFirst ='^\s*(rg|ag|ack|git\s+grep|grep\s+(-\w+\s+)*-\w*[rR]\w*|grep\s.*--recursive|(?i:findstr\s.*/s\b))(?![\w.-])'
    $listFirst = '^\s*(find|(?i:Get-ChildItem|gci|dir|ls)\s.*-(?i:r\w*)|ls\s+.*-\w*R)\b'
    $dir = $cwd
    $hit = $null
    foreach ($seg in ($c -split '&&|\|\||;|(?<![>&|])&(?![>&])|\r?\n')) {
        if ($seg -match '^\s*(cd|pushd|(?i:Set-Location|sl))\s+(\S+)') {
            $t = $Matches[2] -replace '^/([a-zA-Z])/', '$1:/'
            if ($t -notin @("''", '""')) {
                if ($t -match '^([A-Za-z]:|[\\/]|~)') { $dir = $t } elseif ($dir) { $dir = Join-Path $dir $t }
            }
            continue
        }
        if ($seg -notmatch $reader -and $seg -notmatch $listFirst -and $seg -notmatch $searchFirst) { continue }
        # a reader after a pipe reads source only when the first stage reads or lists files (ls src | xargs grep); after
        # git log, cmake or gh it filters their output
        $stages = $seg -split '\|'
        $firstReads = ($stages[0] -cmatch $reader) -or ($stages[0] -match $gitPatch) -or
                      (($stages[0] -match $lister) -and (($stages | Select-Object -Skip 1) -cmatch $reader))
        if (($seg -match $srcRe) -and $firstReads) {
            if ($null -eq $hit) { $hit = @{ text = ''; whole = $false; dir = $dir } }
            $hit.text += " $seg"
            continue
        }
        $first = ($seg -split '\|')[0]
        $readsAfter = ($seg -split '\|', 2).Count -eq 2 -and (($seg -split '\|', 2)[1] -cmatch $reader -or $first -match '-exec')
        if (($first -cmatch $searchFirst) -or (($first -match $listFirst) -and ($readsAfter -or $first -match '\s-exec\s'))) {
            # what it searches: arguments that exist (a log file, build/, another dir), else where it runs
            $targets = @($first -split '\s+' | Where-Object { $_ -and $_ -notmatch '^-' } | Select-Object -Skip 1 | ForEach-Object {
                $a = $_ -replace '^/([a-zA-Z])/', '$1:/'
                $full = if ($a -match '^([A-Za-z]:|[\\/]|~)') { $a } elseif ($dir) { Join-Path $dir $a } else { $a }
                if (Test-Path -LiteralPath $full) { $full } })
            if ($targets.Count -eq 0) { $targets = @($dir) }
            foreach ($d in $targets) { if (Test-RepoDir $d) { return @{ text = ''; whole = $true } } }
        }
    }
    return $hit
}

# (#3523) what a deny line in the log shows of the call: the command (or the Grep arguments) on one line, printable
# ASCII only, cut to 200 characters. Enough to tell a false positive from a real hand search; the log stays on this PC.
function Get-DenyLogText([string]$tool, $in) {
    $t = if ($tool -eq 'Grep') { "pattern=$([string]$in.pattern) path=$([string]$in.path) glob=$([string]$in.glob) type=$([string]$in.type)" } else { [string]$in.command }
    $t = ($t -replace '\s+', ' ' -replace '[^\x20-\x7E]', '?').Trim()
    if ($t.Length -gt 200) { $t = $t.Substring(0, 200) }
    return $t
}

# (#3527) the lookups index staging, ladder and develop only, so a feature-branch work tree is told to read its own files
function Get-DenyReason([string]$branch) {
    $head = 'LOOKUP REQUIRED (#1958, #2266, the user''s rule: no hand searches of source): this searches or prints source files with a shell command or Grep. '
    $tail = ' A lookup that finds nothing means try another lookup (a looser code_grep pattern, another branch), not a grep. Allowed without a lookup: files your branch changed or added, and only when every path in the call is such a file written out in full (src/engine/foo.cpp): a directory, a glob (src/**, *.cpp) or a path you did not change is searched like any other source.'
    if ($branch -in @('staging', 'ladder', 'develop')) {
        return $head + 'Use the deweyserver lookups: mcp__deweyserver__code_find(symbol), code_refs(symbol), code_outline(path), code_grep(pattern, path_glob, branch) (branch: staging, ladder or develop only, not a feature branch; load once with ToolSearch "select:mcp__deweyserver__code_find,mcp__deweyserver__code_refs,mcp__deweyserver__code_outline,mcp__deweyserver__code_grep"), then Read the lines they point at with offset/limit.' + $tail
    }
    return $head + 'The deweyserver lookups (code_find, code_refs, code_outline, code_grep) index staging, ladder and develop only, and code_grep refuses a feature branch, so in this work tree (branch ' + $(if ($branch) { $branch } else { 'unknown' }) + ') read your own checkout: Read with offset/limit, or grep the files your branch changed or added, written out in full (src/engine/foo.cpp). A directory, a glob or a path you did not change is still searched like any other source.'
}

# the tests dot-source this file for the classifier
if ($MyInvocation.InvocationName -eq '.') { return }

$p = [string]$env:CLAUDE_PROJECT_DIR
$off = [string]$env:RAYLIBGAME_LOOKUP_GATE
if ($off -in @('0', 'false', 'off')) { exit 0 }
$userGate = Join-Path $env:USERPROFILE '.claude\hooks\rg-lookup-gate.ps1'
if ((Test-Path $userGate) -and (Select-String -Path $userGate -Pattern 'LOOKUP GATE (#2266)' -SimpleMatch -Quiet)) { exit 0 }
try { $evt = [Console]::In.ReadToEnd() | ConvertFrom-Json } catch { exit 0 }
$sid = ([string]$evt.session_id) -replace '[^A-Za-z0-9_-]', ''
if (-not $sid) { $sid = 'none' }
$log = Join-Path $env:USERPROFILE '.claude\lookup-gate.log'
function Write-GateLog([string]$what) { Add-Content -Path $log -Value "$([DateTime]::UtcNow.ToString('s')) $sid $what" -Encoding ascii }
$tool = [string]$evt.tool_name

# --- PostToolUse(Failure) on a lookup: log a miss (telemetry only; it opens nothing)
if ([string]$evt.hook_event_name -eq 'PostToolUseFailure') {
    if ($tool -match '^mcp__deweyserver__code_') { Write-GateLog "miss-failed $tool" }
    exit 0
}
if ([string]$evt.hook_event_name -eq 'PostToolUse') {
    if ($tool -notmatch '^mcp__deweyserver__code_') { exit 0 }
    $r = $evt.tool_response | ConvertTo-Json -Compress -Depth 8
    $empty = (-not $r) -or $r -match 'total_hits\W{1,6}0\b' -or $r -match '(results|matches|refs|symbols|definitions)\W{1,6}\[\s*\]' -or
             $r -match '(?i)not found|no match|not indexed|unknown branch' -or $r -match '"?error\\?"\s*:'
    if ($empty) { Write-GateLog "miss $tool" }
    exit 0
}

# --- PreToolUse
$cwd = [string]$evt.cwd
if (-not $cwd) { $cwd = $p }
$read = Get-SourceRead $tool $evt.tool_input $cwd
if ($null -eq $read) { exit 0 }

# deweyserver unreachable (outage: its code_* tools may vanish rather than fail): reads are open. Probed at most once a
# minute, 3 s timeout; the answer is cached in the temp dir.
$now = [DateTimeOffset]::UtcNow.ToUnixTimeSeconds()
$probe = Join-Path $env:TEMP 'claude-lookup-probe.txt'
$up = $null
if (Test-Path $probe) { $l = (Get-Content $probe -TotalCount 1) -split ' '; if ($l.Count -eq 2 -and ($now - [long]$l[0]) -le 60) { $up = $l[1] -eq 'up' } }
if ($null -eq $up) {
    $up = $false
    try { $null = Invoke-WebRequest -Uri 'https://mcp.tail68a71f.ts.net/mcp' -Method Head -TimeoutSec 3 -UseBasicParsing; $up = $true }
    catch { if ($_.Exception.Response) { $up = $true } } # any HTTP answer (401, 405...) means the server is there
    Set-Content -Path $probe -Value "$now $(if ($up) { 'up' } else { 'down' })" -Encoding ascii
}
if (-not $up) { Write-GateLog "allow server-down"; exit 0 }

# every named source path is one of this branch's own changes (committed since its base, staged, unstaged or untracked)
$paths = @([regex]::Matches(($read.text -replace '\\', '/'), '(?<![\w:])(?:[\w.-]+:)?((?:src|tests|resources)/[\w./-]*)') | ForEach-Object {
    if ($_.Value -match '^[\w.-]+:(src|tests|resources)/') { '#indexed-ref' } else { $_.Groups[1].Value.TrimEnd('/', '.') } })
if (-not $read.whole -and $paths.Count -gt 0 -and $paths -notcontains '#indexed-ref') {
    if ($read.dir) { $cwd = $read.dir } # the checkout the command cd'd into
    # the branch's own base: of staging and ladder, the one it differs from least (a ladder branch against staging
    # would count all of ladder as its own)
    $changed = $null
    foreach ($b in @('origin/staging', 'origin/ladder')) {
        $mb = git -C $cwd merge-base HEAD $b 2>$null
        if (-not $mb) { continue }
        $d = @(git -C $cwd diff --name-only $mb 2>$null)
        if ($null -eq $changed -or $d.Count -lt $changed.Count) { $changed = $d }
    }
    if ($null -eq $changed) { $changed = @() }
    $changed += git -C $cwd ls-files --others --exclude-standard -- src tests resources 2>$null
    $own = $true
    foreach ($q in $paths) { if ($changed -notcontains $q) { $own = $false; break } }
    if ($own) { Write-GateLog "allow own"; exit 0 }
}

Write-GateLog "deny $tool | $(Get-DenyLogText $tool $evt.tool_input)"
$branch = [string](git -C $cwd rev-parse --abbrev-ref HEAD 2>$null)
$why = Get-DenyReason $branch
@{ hookSpecificOutput = @{ hookEventName = 'PreToolUse'; permissionDecision = 'deny'; permissionDecisionReason = $why } } | ConvertTo-Json -Compress -Depth 4
exit 0
