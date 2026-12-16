@echo off
rem Type II run to 10^18 (tag T2main), chained so it finishes without supervision.
rem Resumable: run this file again; finished sieve chunks are skipped.
cd /d "%~dp0"
py -3 test_sieve.py filters2_T2_12000.npz > T2main_test_sieve.log 2>&1
findstr /c:"ALL MATCH" T2main_test_sieve.log >nul || (echo TEST_SIEVE FAILED - stopping >> T2main_chain.log & exit /b 1)
echo test_sieve ALL MATCH >> T2main_chain.log
py -3 sieve.py filters2_T2_12000.npz 1e19 --tag T2main --kchunk 65536 --cap 400000 --kend 38666240 --s1max 96 --s1cap 1500 >> T2main.log 2>&1 || (echo SIEVE FAILED >> T2main_chain.log & exit /b 1)
echo sieve done >> T2main_chain.log
py -3 compare_runs.py coverage 1e18 T2main >> T2main_chain.log 2>&1
py -3 check_squares.py filters2_T2_12000.npz T2main_progress.jsonl --s1max 96 --s1cap 1500 >> T2main_chain.log 2>&1
py -3 resolve_survivors.py T2main_survivors.txt --type2 --procs 20 > T2main_resolve.log 2>&1
type T2main_resolve.log >> T2main_chain.log
py -3 verify_certs.py T2main_survivors.txt T2main_resolved.txt --type2 >> T2main_chain.log 2>&1
echo chain finished >> T2main_chain.log
