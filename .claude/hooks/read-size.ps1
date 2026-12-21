# RaylibGame READ SIZE hint (#3584, fix 5): PreToolUse on Read. A Read with no `limit` of a text file over 600 lines
# (GUESS, from the token-burn audit) is refused with the line count and how to read it in parts: every later call of
# the session re-reads what a whole-file Read put in the context. Under 600 lines, or with a `limit`, it is allowed
# silently. Images, PDFs, notebooks, network paths and missing files are never touched.
# Off switch: RAYLIBGAME_READ_SIZE=0. Tests: powershell -NoProfile -File .claude/hooks/read-size.tests.ps1
$ErrorActionPreference = 'SilentlyContinue'
$script:ReadSizeMaxLines = 600

# The number of lines Read would return without a limit, or $null when the call is allowed.
function Get-ReadOverflow($in) {
    $path = [string]$in.file_path
    if (-not $path) { return $null }
    if ($null -ne $in.limit -and "$($in.limit)" -ne '') { return $null }
    if ($path -match '^(\\\\|//)') { return $null }
    if ($path -match '\.(png|jpe?g|gif|webp|bmp|ico|svg|pdf|ipynb)$') { return $null }
    $p = $path -replace '^/([a-zA-Z])/', '$1:/'
    if (-not (Test-Path -LiteralPath $p -PathType Leaf)) { return $null }
    $n = 0
    foreach ($ln in [IO.File]::ReadLines($p)) { $n++ }
    $off = 0
    if ($null -ne $in.offset -and "$($in.offset)" -match '^\d+$') { $off = [int]"$($in.offset)" }
    $rest = $n - [Math]::Max(0, $off - 1)
    if ($rest -gt $script:ReadSizeMaxLines) { return $n }
    return $null
}

if ($MyInvocation.InvocationName -eq '.') { return }
if ("$env:RAYLIBGAME_READ_SIZE" -eq '0') { exit 0 }
try { $evt = [Console]::In.ReadToEnd() | ConvertFrom-Json } catch { exit 0 }
if ("$($evt.tool_name)" -ne 'Read') { exit 0 }
$n = Get-ReadOverflow $evt.tool_input
if ($null -eq $n) { exit 0 }
$why = "read-size (#3584): $($evt.tool_input.file_path) has $n lines; a whole-file Read stays in the context for every later call. Re-call Read with offset and limit (e.g. limit 200), or for source use code_outline / code_body / code_grep first."
@{ hookSpecificOutput = @{ hookEventName = 'PreToolUse'; permissionDecision = 'deny'; permissionDecisionReason = $why } } | ConvertTo-Json -Compress -Depth 4
exit 0
