#!/bin/bash
# pinned/merge2Dbed.pl: HOMER's merge2Dbed.pl with the endpoints of each chromosome
# taken in input order (their "p-N" ids) before the stable sort by start, in place of
# Perl's random hash order; nothing else changes.
cd "$(dirname "$0")"; mkdir -p pinned
sed 's/my @peaks = sort {$a->{'"'"'s'"'"'} <=> $b->{'"'"'s'"'"'}} values %{$peaks{$c}};/my @peaks = sort {$a->{'"'"'s'"'"'} <=> $b->{'"'"'s'"'"'}} map {$peaks{$c}->{$_}} sort {substr($a,2) <=> substr($b,2)} keys %{$peaks{$c}};/' /home/user/reference/homer/bin/merge2Dbed.pl > pinned/merge2Dbed.pl.new
cmp -s pinned/merge2Dbed.pl.new pinned/merge2Dbed.pl || mv pinned/merge2Dbed.pl.new pinned/merge2Dbed.pl; rm -f pinned/merge2Dbed.pl.new
