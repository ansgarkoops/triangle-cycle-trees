# run_suite_newrule.sh  version 1.1  (2026-12-13: relative paths for the public release)
P=${PLANTRI:-plantri}
LOG=plantri_results_newrule.log
: > $LOG
(for n in 4 5 6 7 8 9 10; do $P $n 2>/dev/null | python3 plantri_suite.py $n all; done
 $P 11 0/4 2>/dev/null | python3 plantri_suite.py 11 all
 $P 11 1/4 2>/dev/null | python3 plantri_suite.py 11 all
 $P 12 0/2 2>/dev/null | python3 plantri_suite.py 12 6
 $P 13 0/2 2>/dev/null | python3 plantri_suite.py 13 1
 $P 14 0/20 2>/dev/null | python3 plantri_suite.py 14 1) >> $LOG 2>&1 &
($P 11 2/4 2>/dev/null | python3 plantri_suite.py 11 all
 $P 11 3/4 2>/dev/null | python3 plantri_suite.py 11 all
 $P 12 1/2 2>/dev/null | python3 plantri_suite.py 12 6
 $P 13 1/2 2>/dev/null | python3 plantri_suite.py 13 1
 $P 14 1/20 2>/dev/null | python3 plantri_suite.py 14 1) >> $LOG 2>&1 &
wait
echo SUITE DONE >> $LOG
