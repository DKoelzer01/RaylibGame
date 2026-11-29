#!/bin/bash
# (#2467) A background session that sits blocked for more than BLOCKED_MINUTES (default 10) raises a Windows toast and a line in
# build/blocked-alerts.log, from outside the session. Two shapes (a Progression restart sat 9 h on a permission prompt, a
# session waited 3 h on a question nobody read):
#   - its transcript's last entry is an assistant tool call with no result and nothing written for 10 min: a permission
#     prompt (or a tool that has run that long: the alert says "possibly");
#   - its last entry is an assistant message ending in "?" and the session is idle: a question waiting for an answer.
# Each (session, transcript-size) alerts once. Run it every 5 minutes (tools/coord/blocked_alert.sh --install does that as a
# Windows scheduled task, run once by the user or the coordinator); --dry prints instead of toasting. Also comments on issue #2489 so the alert reaches the user away from the PC.
#   tools/coord/blocked_alert.sh [--dry] [--install]
set -u
dry=0
[ "${1:-}" = --dry ] && dry=1
if [ "${1:-}" = --install ]; then
    here=$(cd "$(dirname "$0")" && pwd -W 2>/dev/null || pwd)
    schtasks //Create //F //SC MINUTE //MO 5 //TN "RaylibGame blocked-session alert" \
        //TR "\"C:\Program Files\Git\bin\bash.exe\" -lc \"$(cygpath -u "$here")/blocked_alert.sh\"" && echo "installed: every 5 minutes"
    exit $?
fi
mins=${BLOCKED_MINUTES:-10}
projects="${HOME}/.claude/projects"
state="${BLOCKED_STATE:-$(dirname "$0")/../../build/blocked-alerts.state}"
log="$(dirname "$state")/blocked-alerts.log"
mkdir -p "$(dirname "$state")"; touch "$state"
now=$(date +%s)

claude agents --json 2>/dev/null | perl -MJSON::PP -0777 -ne '
    my $a = eval { decode_json($_) } || [];
    for my $s (@$a) { next unless ($s->{kind} // "") eq "background";
        print join("\t", map { $s->{$_} // "" } qw(name sessionId status)), "\n"; }' |
while IFS=$'\t' read -r name sid status; do
    t=$(ls "$projects"/*/"$sid".jsonl 2>/dev/null | head -1); [ -n "$t" ] || continue
    age=$(( now - $(stat -c %Y "$t") ))
    [ "$age" -ge $((mins * 60)) ] || continue
    # the last user or assistant record (attachments, snapshots and mode records come after it)
    kind=$(tail -n 60 "$t" | tac | perl -MJSON::PP -ne '
        my $o = eval { decode_json($_) } or next; my $ty = $o->{type} // ""; next unless $ty eq "assistant" || $ty eq "user";
        exit unless $ty eq "assistant";
        my @c = @{ $o->{message}{content} // [] };
        if (grep { ($_->{type} // "") eq "tool_use" } @c) { print "prompt"; exit }
        my ($txt) = grep { ($_->{type} // "") eq "text" } reverse @c;
        print "question" if $txt && $txt->{text} =~ /\?\s*$/; exit')
    [ "$kind" = question ] && [ "$status" != idle ] && continue
    [ -n "$kind" ] || continue
    key="$sid:$(stat -c %s "$t")"
    grep -qxF "$key" "$state" && continue
    echo "$key" >> "$state"
    if [ $kind = prompt ]; then msg="$name: no progress for $((age / 60)) min on a tool call: possibly a permission prompt"
    else msg="$name: a question has been waiting $((age / 60)) min"; fi
    echo "$(date -Is) $msg" >> "$log"
    echo "blocked_alert: $msg"
    # Away from the PC a toast reaches nobody: also a comment on the alerts issue (GitHub notifies the user's phone). BLOCKED_GH_ISSUE=0: off.
    [ $dry = 0 ] && [ "${BLOCKED_GH_ISSUE:-2489}" != 0 ] && gh issue comment "${BLOCKED_GH_ISSUE:-2489}" --repo DKoelzer01/RaylibGame --body "$msg" > /dev/null 2>&1
    if [ $dry = 0 ]; then
        powershell -NoProfile -ExecutionPolicy Bypass -Command "
            [void][Windows.UI.Notifications.ToastNotificationManager, Windows.UI.Notifications, ContentType=WindowsRuntime]
            \$x = [Windows.UI.Notifications.ToastNotificationManager]::GetTemplateContent('ToastText02')
            \$n = \$x.GetElementsByTagName('text'); \$n.Item(0).AppendChild(\$x.CreateTextNode('Session blocked')) | Out-Null
            \$n.Item(1).AppendChild(\$x.CreateTextNode('$msg')) | Out-Null
            [Windows.UI.Notifications.ToastNotificationManager]::CreateToastNotifier('RaylibGame').Show([Windows.UI.Notifications.ToastNotification]::new(\$x))" > /dev/null 2>&1
    fi
done
