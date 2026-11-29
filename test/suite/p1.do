* p1.do - launch wrapper for every suite job:  stata -e do p1.do <dofile> [args]
* Sets the number of Stata-MP processors for the job, then runs the do-file with its arguments.
* Default 1: wooldid gains nothing from Stata-MP threads (measured: every workload tried
* was as fast or faster on one processor), while a pool of multi-threaded instances oversubscribes
* the machine. Override with the environment variable WOOLDID_SUITE_PROCS.
* Stata names the batch log after the LAST command-line token, so the log is still <dofile>.log
* (or the last argument's name), exactly as without the wrapper.
local p : environment WOOLDID_SUITE_PROCS
if "`p'" == "" local p 1
cap set processors `p'
gettoken f 0 : 0
do `"`f'"' `0'
