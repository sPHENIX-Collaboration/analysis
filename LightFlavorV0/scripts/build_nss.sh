#!/bin/bash
# Build the NSiSeedTable module (src/nsiseedtable: event / vertex table with the silicon-seed counts) against the
# release of the production stages (REL_PROD of the set) and install it in $LFV0_OUT/install/<release>.
# The build directory is node-local ($LFV0_SCRATCH); nothing is written into the clone.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
source /opt/sphenix/core/bin/sphenix_setup.sh -n $REL_PROD > /dev/null 2>&1
BD=$LFV0_SCRATCH/nssbuild_$REL_PROD; LOG=$G/build_nss_$REL_PROD.txt
rm -rf $BD; mkdir -p $BD/src $BD/build; cp $LFV0_PKG/src/nsiseedtable/* $BD/src/
echo "BUILDNSS start $(date) release $REL_PROD OFFLINE_MAIN=$OFFLINE_MAIN" > $LOG
( cd $BD/src && libtoolize --force && aclocal && automake -a --add-missing && autoconf ) >> $LOG 2>&1
( cd $BD/build && ../src/configure --prefix=$BD/install && nice -n 19 make -j2 install ) >> $LOG 2>&1; rc=$?
[ $rc = 0 ] && [ -s $BD/install/lib/libNSiSeedTable.so ] || { echo "BUILDNSS FAILED rc $rc" | tee -a $LOG; exit 1; }
mkdir -p $NSSINST && cp -a $BD/install/* $NSSINST/ && chmod -R go-rwx $LFV0_OUT/install
echo "BUILDNSS done $(date) $(md5sum $NSSINST/lib/libNSiSeedTable.so.0.0.0 | cut -c1-12) -> $NSSINST" | tee -a $LOG
lfv0_prov build_nss "$NSSINST"
