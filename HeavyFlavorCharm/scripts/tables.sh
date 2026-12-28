#!/bin/bash
# HeavyFlavorCharm stage "tables": the numbers (LaTeX macros) and tables of the rate sections of the analysis note, made by the note's own scripts
# (tables/mk_p7*.py, unchanged) from the result files of the stages of the result set.
# The scripts read a logs/ directory laid out like the note's. The stage builds one: every file of the note's logs/p7*/ as a link, and the files
# that a stage of this package makes (config/tables_map.txt) replaced by the result file of that stage. The other log files (driver logs and
# studies that are not in the package) stay those of the note; tables.log says for every file where it comes from.
# usage: scripts/tables.sh [tag] [tag of the stage outputs, default: the same tag]
#   TAB_SRC_<stage>=<directory>  takes the result files of a stage from another directory;  TAB_SRC_<stage>=note  keeps the note's files
# output: $HFC_OUT/$HFC_SET/tables[_<tag>]/analysis_note/tables/{numbers_p7*.tex, tab_p7*.tex}; log tables.log with "TABLES DONE" or "TABLES STOP"
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" || exit 1
A=$(hfc_newdir tables "$1") || exit 1
SRC=${2:-$1}
cd $A; exec > tables.log 2>&1
echo "TABLES start $(date) host $(hostname -s) set $HFC_SET package $HFC_TOP note $NOTE"
mkdir -p scripts/p7h logs analysis_note/tables
cp $HFC_TOP/tables/mk_p7*.py scripts/ || { echo "TABLES STOP: no table scripts"; exit 1; }
echo "TABLES scripts: $(cd scripts && md5sum mk_p7*.py | awk '{printf "%s %s; ", $2, substr($1, 1, 12)}')"
# inputs taken from the note itself: its older number file (the scripts check that no macro name is used twice) and one macro a script reads a constant from
cp $NOTE/analysis_note/tables/numbers.tex analysis_note/tables/ && cp $NOTE/scripts/p7h/kvf10.C scripts/p7h/ || { echo "TABLES STOP: note inputs"; exit 1; }
for d in $NOTE/logs/p7 $NOTE/logs/p7[a-z]; do
  [ -d $d ] || continue; mkdir logs/$(basename $d)
  for f in $d/*; do [ -f $f ] && ln -s $f logs/$(basename $d)/; done
done
n=0; nn=0
while read stage file log pre; do
  case $stage in \#* | "") continue ;; esac
  eval d=\$TAB_SRC_$stage; [ -n "$d" ] || d=$HFC_OUT/$HFC_SET/${stage}${SRC:+_$SRC}
  if [ "$d" = note ]; then nn=$((nn + 1)); echo "TABLES $log: file of the note (TAB_SRC_$stage=note)"; continue; fi
  [ -s $d/$file ] || { echo "TABLES STOP: no $d/$file - run stage $stage with this tag, or set TAB_SRC_$stage"; exit 1; }
  rm -f logs/$log; cp $d/$file logs/$log
  if [ -n "$pre" ]; then
    # the scripts ask for the end marker and the error count of the step that made the file: both are taken from the log of the stage
    e=$(grep -h "error lines" $d/$stage.log | tail -1 | awk '{print $NF}'); dn=$(grep -h " DONE " $d/$stage.log | tail -1 | sed 's/^[A-Z]* DONE //')
    [ -n "$dn" ] && [ -n "$e" ] || { echo "TABLES STOP: stage $stage did not end with DONE ($d/$stage.log)"; exit 1; }
    echo "$pre error lines $e" >> logs/$log; echo "$pre DONE $dn" >> logs/$log
  fi
  n=$((n + 1)); echo "TABLES $log <- $stage/$file ($d): $(cmp -s logs/$log $NOTE/logs/$log && echo "identical to the file of the note" || echo "differs from the file of the note in $(diff $NOTE/logs/$log logs/$log 2> /dev/null | grep -c '^[<>]') lines")"
done < $HFC_TOP/config/tables_map.txt
echo "TABLES log files from the stages of the package $n, kept from the note by request $nn"
ok=1
for s in rate b c e; do
  python3 $HFC_TOP/tables/runmk.py scripts/mk_p7$s.py $A/opened.txt > mk_p7$s.out 2>&1; rc=$?
  echo "TABLES mk_p7$s.py rc $rc: $(tail -1 mk_p7$s.out | cut -c1-200)"; [ $rc = 0 ] || ok=0
done
grep "/scripts/\.\./logs/" opened.txt | sed 's#.*/scripts/\.\./logs/##' | sort -u > logs_read.txt
: > logs_read_note.txt; ns=0
while read f; do if [ -L logs/$f ]; then echo $f >> logs_read_note.txt; else ns=$((ns + 1)); fi; done < logs_read.txt
echo "TABLES log files read by the scripts: $(wc -l < logs_read.txt) | made by the stages of the package $ns | files of the note $(wc -l < logs_read_note.txt) (logs_read_note.txt)"
echo "TABLES map lines that no script reads: $(grep -v '^#' $HFC_TOP/config/tables_map.txt | awk 'NF {print $3}' | grep -v -x -F -f logs_read.txt | tr '\n' ' ')"
echo "TABLES written: $(ls analysis_note/tables | grep -v '^numbers.tex$' | wc -l) files"
[ $ok = 1 ] && echo "TABLES DONE $(date)" || echo "TABLES STOP: a script failed $(date)"
