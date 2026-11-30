#!/bin/bash
# (#2469, tier 2 of the process audit) Green PRs nobody labelled: open, not a draft, into staging, every check passed, no
# `ready` label, no `wip`/`hold` label, last updated at least N hours ago. One line each, for the coordinator's report or a
# board_post to the owner; nothing is posted or changed here.
#   tools/coord/pr_sweep.sh [HOURS=6]        exit 0 always (the list is the answer); "none" when empty
# Needs gh and perl (JSON::PP); no jq or python on this PC.
hours=${1:-6}
gh pr list --state open --base staging --limit 100 \
    --json number,title,isDraft,labels,updatedAt,headRefName,statusCheckRollup \
  | perl -MJSON::PP -MTime::Local -e '
      my ($hours) = @ARGV; local $/; my $d = decode_json(<STDIN>); my $n = 0; my $now = time;
      for my $p (@$d) {
          next if $p->{isDraft};
          my %l = map { $_->{name} => 1 } @{ $p->{labels} };
          next if $l{ready} || $l{wip} || $l{hold} || $l{"do not merge"};
          my @c = @{ $p->{statusCheckRollup} || [] };
          next unless @c;
          next if grep { ($_->{status} // "COMPLETED") ne "COMPLETED" || (($_->{conclusion} // $_->{state} // "") !~ /^(SUCCESS|NEUTRAL|SKIPPED)$/) } @c;
          my ($y, $mo, $da, $h, $mi, $s) = $p->{updatedAt} =~ /^(\d+)-(\d+)-(\d+)T(\d+):(\d+):(\d+)/ or next;
          my $age = ($now - timegm($s, $mi, $h, $da, $mo - 1, $y)) / 3600;
          next if $age < $hours;
          printf "#%d (%s): green, no ready label, idle %.1f h, branch %s\n", $p->{number}, $p->{title}, $age, $p->{headRefName};
          $n++;
      }
      print "none\n" unless $n;
  ' "$hours"
