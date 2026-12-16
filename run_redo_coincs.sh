#!/bin/bash
# Runs on an execute point: replay a day with the live run's own pycbc,
# priming the background with the end of the previous day
set -e
DATE=${1:?usage: run_o4_check.sh DATE PREV_DATE FIT_DATE START_GPS [extra args]}
PREV=$2
FITS=fits_$3
START=$4
shift 4
PYCBC_VERSION=2.12.1
PY=/cvmfs/software.igwn.org/conda/envs/igwn-py311/bin/python
# fetch the pycbc release wheel (compiled extensions included) and unpack
# it; the igwn python only provides the third-party dependencies
$PY -m pip download "pycbc==${PYCBC_VERSION}" --no-deps --only-binary=:all: \
	--quiet -d wheel
unzip -q wheel/pycbc-${PYCBC_VERSION}-*.whl
export PYTHONPATH=$PWD
export PYTHONUNBUFFERED=1
# ifo order L1 H1 is that of the live coincer
$PY redo_coincs.py \
	--trigger-dir "$PREV" "$DATE" \
	--start-time "$START" \
	--output-file "O4-check-v2121-$DATE.hdf" \
	--ifar-remove-threshold None 1.0 \
	--ifos 'L1' 'H1' \
	--coinc-path pycbc/events/coinc.py \
	--bank-file bank.hdf \
	--statistic-files H1L1-PTA_HISTOGRAM_O4.hdf $FITS/H1-FIT_OVER_PARAM-*.hdf $FITS/L1-FIT_OVER_PARAM-*.hdf \
	"$@"
