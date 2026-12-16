@echo off
rem Type II run, laptop share of 10^18..10^19 (tag T2main, chunks 590-3773, k < 247332864, n < 6.4e18).
rem Resumable: run this file again; finished sieve chunks are skipped.
cd /d "%~dp0"
echo part2 started %date% %time% >> T2main_chain.log
py -3 sieve.py filters2_T2_12000.npz 1e19 --tag T2main --kchunk 65536 --cap 400000 --kstart 38666240 --kend 247332864 --s1max 96 --s1cap 1500 >> T2main_part2.log 2>&1 || (echo PART2 SIEVE FAILED >> T2main_chain.log & exit /b 1)
echo part2 sieve done %date% %time% >> T2main_chain.log
py -3 compare_runs.py coverage 6.4e18 T2main >> T2main_chain.log 2>&1
py -3 check_squares.py filters2_T2_12000.npz T2main_progress.jsonl --s1max 96 --s1cap 1500 >> T2main_chain.log 2>&1
py -3 resolve_survivors.py T2main_survivors.txt --type2 --procs 20 > T2main_resolve2.log 2>&1
type T2main_resolve2.log >> T2main_chain.log
py -3 verify_certs.py T2main_survivors.txt T2main_resolved.txt --type2 >> T2main_chain.log 2>&1
echo part2 chain finished %date% %time% >> T2main_chain.log
