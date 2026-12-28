#!/bin/bash
# emb_snapshot.sh <TrkEmbedding directory> <destination directory>
# Frozen copy of the TrkEmbedding package for a Condor submission; prints the directory of the copy (the only output on success).
#   The files tracked by git are copied to <destination>/TrkEmbedding_<commit>_<8 characters of the md5 of the content> and made
#   read-only; an identical copy that exists already is reused. The package must have no uncommitted change (git status of the
#   directory); LFV0_SNAPDIRTY=1 copies the working tree anyway and marks the name with "_dirty".
#   Run-dependent inputs (maps, masks, tables) are not in the copy: the job takes them from SHAREDIR (util/shared.sh), as before.
#   LFV0_DRYRUN=1 prints the name without copying.
SRC=$(cd "$1" 2> /dev/null && pwd); DEST=$2
[ -s "$SRC/run/job_emb.sh" ] && [ -n "$DEST" ] || { echo "usage: emb_snapshot.sh <TrkEmbedding directory> <destination directory>"; exit 2; }
rev=$(git -C $SRC rev-parse --short HEAD 2> /dev/null) || { echo "emb_snapshot.sh: $SRC is not in a git clone"; exit 2; }
nd=$(git -C $SRC status --porcelain . | wc -l); tag=$rev
[ $nd = 0 ] || { [ -n "$LFV0_SNAPDIRTY" ] || { echo "emb_snapshot.sh: $nd uncommitted change(s) in $SRC: commit them, or set LFV0_SNAPDIRTY=1"; exit 3; }; tag=${rev}_dirty; }
chk() { (cd $1 && git -C $SRC ls-files -z . | xargs -0 md5sum 2>&1 | md5sum | cut -c1-8); }   # md5 of "md5 name" of the tracked files, read in directory $1
sum=$(chk $SRC); D=$DEST/TrkEmbedding_${tag}_$sum
[ -n "$LFV0_DRYRUN" ] && { echo $D; exit 0; }
[ -s $D/SNAPSHOT.txt ] && [ "$(chk $D)" = $sum ] && { echo $D; exit 0; }
[ -e $D ] && { echo "emb_snapshot.sh: $D exists but is not a complete copy of $SRC"; exit 4; }
W=$D.tmp$$; mkdir -p $W || { echo "emb_snapshot.sh: cannot create $W"; exit 4; }
(cd $SRC && git ls-files -z . | tar --null -T - -cf -) | tar -C $W -xf - || { echo "emb_snapshot.sh: copy to $W failed"; exit 4; }
[ "$(chk $W)" = $sum ] || { echo "emb_snapshot.sh: $SRC changed during the copy ($W left for inspection); submit again"; exit 5; }
echo "TrkEmbedding snapshot | source $SRC | clone HEAD $rev | last commit of the package: $(git -C $SRC log -1 --format='%h %ad %s' --date=format:'%F %T' -- . | cut -c1-110) | uncommitted changes $nd | files $(git -C $SRC ls-files . | wc -l) | md5 $sum | made $(date '+%F %T') by $USER on $(hostname -s)" > $W/SNAPSHOT.txt
mv $W $D && chmod -R a-w,go-rwx $D || { echo "emb_snapshot.sh: cannot finish $D"; exit 4; }
echo $D
