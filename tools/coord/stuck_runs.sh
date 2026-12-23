#!/bin/bash
# (#5776) One line per stuck "PR checks" run: a job queued STUCK_MINUTES (30) or more while a job of a run created after
# it was queued has started, or fewer than STUCK_RUNNING (30) PR-checks jobs are running (#5754: no runner). Read-only
# (gh run list / gh run view): no cancel, no rerun. No output = nothing stuck; exit non-zero = gh failed, so unknown.
#   tools/coord/stuck_runs.sh        also run by tools/coord/watch.sh; needs gh, bash and perl
exec perl - <<'EOF'
use strict; use warnings; use JSON::PP; use Time::Local qw(timegm);
my @repo = ("--repo", "DKoelzer01/RaylibGame");
my $age = 60 * ($ENV{STUCK_MINUTES} // 30);
my $cap = $ENV{STUCK_RUNNING} // 30;
# gh prints 0001-01-01 for "not yet"
sub ts { ($_[0] // "") =~ /^(\d{4})-(\d\d)-(\d\d)T(\d\d):(\d\d):(\d\d)Z$/ && $1 > 1 ? timegm($6, $5, $4, $3, $2 - 1, $1) : undef }
sub gh {
    open my $h, "-|", "gh", @_ or die "stuck_runs: cannot run gh\n";
    local $/; my $out = <$h>;
    close $h or die "stuck_runs: gh $_[0] $_[1] failed\n";
    return decode_json($out);
}
my $now = ts($ENV{STUCK_NOW}) // time;
my %run; # by id: a run can move from one list to the other between the two calls
for my $st (qw(queued in_progress)) {
    $run{ $_->{databaseId} } = $_ for @{ gh("run", "list", @repo, "--workflow", "pr-checks.yml", "--status", $st,
                                             "--limit", "100", "--json", "databaseId,headBranch,createdAt,startedAt") };
}
exit 0 unless grep { $now - ts($_->{startedAt}) >= $age } values %run; # nothing old enough: no `run view` calls
my (@starts, %queued);
my $running = 0;
for my $id (sort keys %run) {
    my $begun = ts($run{$id}{startedAt}); # reset by a rerun, unlike createdAt
    for my $j (@{ gh("run", "view", $id, @repo, "--json", "jobs")->{jobs} }) {
        if ($j->{status} eq "queued") {
            my $since = ts($j->{startedAt}) // $begun;
            push @{ $queued{$id} }, [ $since, $j->{name} ] if $now - $since >= $age;
        } else {
            $running++ if $j->{status} eq "in_progress";
            push @starts, ts($run{$id}{createdAt}) if defined ts($j->{startedAt}); # creation time of each started job's run
        }
    }
}
for my $id (sort keys %queued) {
    my ($first, @more) = sort { $a->[0] <=> $b->[0] } @{ $queued{$id} };
    my $newer = grep { $_ > $first->[0] } @starts; # created before it was queued: may be ahead of it (FIFO)
    next unless $newer || $running < $cap; # all runners busy and nothing overtook it: just waiting its turn
    printf "PR checks run %s (%s) is stuck: \"%s\" queued %d min%s; %s\n", $id, $run{$id}{headBranch}, $first->[1],
        ($now - $first->[0]) / 60, (@more ? " (+" . @more . " more jobs)" : ""),
        ($newer ? "newer runs' jobs have started" : "only $running jobs running");
}
EOF
