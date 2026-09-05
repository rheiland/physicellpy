for i in 1 2 3 4 5 6 7 8; do
  echo "=== run $i ==="
  PYTHONPATH=/Users/heiland/git/physicellpy/build:$PYTHONPATH \
  python3 run_sim.py > /tmp/monolayer_6thread_run_$i.log 2>&1
  echo "exit code: $?"
  tail -2 /tmp/monolayer_6thread_run_$i.log
done
