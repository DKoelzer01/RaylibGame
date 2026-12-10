# (#1958) SessionStart hook: the deweyserver code and issue lookups are deferred MCP tools, so a session has to load them
# with ToolSearch before it can call them, and sessions fell back to grep/cat over the source instead (0 code_* calls in
# four topic sessions, 2026-11-26; shell read/search output is ~40% of the tool-result tokens). A SessionStart hook's stdout
# becomes context: print the exact line to load them and the rule. No network, no git: it must be instant.
# (#3525) Where the user-level hook ~/.claude/hooks/rg-lookups-first.ps1 is installed it already prints the rule
# ("LOOKUPS REQUIRED ..."), so this one prints only what that note lacks: the line that loads the tools.
# Tests: powershell -NoProfile -File .claude/hooks/startup-hooks.tests.ps1
$ErrorActionPreference = 'SilentlyContinue'

# The text, pure. $userRule: the user-level hook prints the rule in this session.
function Get-LookupsFirstText([bool]$userRule) {
    $tools = 'mcp__deweyserver__code_find,mcp__deweyserver__code_refs,mcp__deweyserver__code_outline,mcp__deweyserver__code_grep,mcp__deweyserver__issue_search,mcp__deweyserver__ci_summary'
    $tail = 'Run builds and tests through tools/quiet.sh. If deweyserver failed to connect at startup, /mcp reconnects it.'
    if ($userRule) {
        return "LOAD THE LOOKUPS (#1958): run ToolSearch query ""select:$tools"" now (the rule is the LOOKUPS REQUIRED note in this context; they index staging, ladder and develop, refreshed every 15 min). $tail"
    }
    return "CODE LOOKUPS FIRST (#1958): load the deweyserver lookups now with ToolSearch query ""select:$tools"" and use them before grep/rg/cat/sed over src/, tests/ or resources/ (a few lines per answer; they index staging, ladder and develop, refreshed every 15 min). Grep or read the files yourself only for code your branch changed. $tail"
}

# the tests dot-source this file for the text
if ($MyInvocation.InvocationName -eq '.') { return }

$userRule = $false
try {
    $u = Join-Path $env:USERPROFILE '.claude\hooks\rg-lookups-first.ps1'
    $userRule = (Test-Path $u) -and [bool](Select-String -Path $u -Pattern 'LOOKUPS REQUIRED' -SimpleMatch -Quiet)
} catch {}
Write-Output (Get-LookupsFirstText $userRule)
exit 0
