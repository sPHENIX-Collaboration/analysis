Tables made in this clone are written here and are not tracked: the drift-velocity and merge-shift
lines of runs prepared here (`vdrift_<tag>.txt`, `tpcshift_<tag>.txt`; steps 1 and 5 of "Preparing a
run that is not in the list") and hit-shift tables of a new CDB tag. The tables of the prepared runs
are in `tables/` of the shared directory (`SHAREDIR`, see `util/shared.sh` and the main README). A
run is looked up in the table here first and in the shared table second; a hit-shift table here is
used before the shared one.
