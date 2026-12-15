# jobs.sh  version 1.0  (2026-11-29)
(python3 run_random.py 255 5000 0; python3 run_random.py 1000 2000 0; python3 run_random.py 4000 500 0) > log_a.txt 2>&1 &
(python3 run_random.py 255 5000 5000; python3 run_random.py 1000 2000 2000; python3 run_random.py 4000 500 500) > log_b.txt 2>&1 &
wait
