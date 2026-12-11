#!/usr/bin/env bash
# Run the tutorial macro locally / in an interactive session.
#
#   ./run_local.sh data [nevents]   uses data.list
#   ./run_local.sh sim  [nevents]   uses sim_calo.list, sim_truth.list, sim_g4hits.list
#
# Lists hold file names only; Fun4All finds the files (FROG). Make your own lists with e.g.
#   CreateDstList.pl DST_CALOFITTING --dataset run2pp --tag ana509_2024p022_v001 --run 47289
#
# MYINSTALL is where you installed libcalotreemaker (see ../README.md).

mode=${1:-data}
nevents=${2:-100}
MYINSTALL=${MYINSTALL:-$HOME/install}

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source /opt/sphenix/core/bin/setup_local.sh $MYINSTALL  # puts your libraries in front of the release

cd "$(dirname "$0")"
if [ "$mode" = "data" ]; then
  root.exe -q -b "Fun4All_CaloTreeMaker.C(\"data.list\", \"\", \"\", \"calotree_data.root\", ${nevents})"
elif [ "$mode" = "sim" ]; then
  root.exe -q -b "Fun4All_CaloTreeMaker.C(\"sim_calo.list\", \"sim_truth.list\", \"sim_g4hits.list\", \"calotree_sim.root\", ${nevents})"
else
  echo "usage: $0 data|sim [nevents]"
  exit 1
fi
