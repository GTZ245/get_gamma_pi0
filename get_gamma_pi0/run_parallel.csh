#!/bin/csh

# One-file wrapper and worker for 104 x 13 parallel Condor jobs.
#
# Outside the SL7 container:
#   ./run_parallel.csh PROCESS
#
# Inside the SL7 container, the script reinvokes itself as:
#   ./run_parallel.csh --inside PROCESS

if ( "$1" != "--inside" ) then
  if ( $#argv != 1 ) then
    echo "Usage: $0 PROCESS"
    exit 1
  endif

  source /opt/phenix/core/bin/phenix_alma9_setup.csh -n
  sl7cmd ./run_parallel.csh --inside $1
  exit $status
endif

if ( $#argv != 2 ) then
  echo "Usage inside container: $0 --inside PROCESS"
  exit 1
endif

source /opt/phenix/core/bin/phenix_setup.csh -n

set PROCESS = $2
set NCUT = 13
set SYSTEM = 2
set MODE = 0
set INPUT_DIR = /phenix/plhf/tongzhouguo/taxi/Run12CuAu200MinBias/19325/data

setenv MYINSTALL /direct/phenix+u/tongzhouguo/install
setenv LD_LIBRARY_PATH ${MYINSTALL}/lib:${LD_LIBRARY_PATH}

@ FILE_INDEX = $PROCESS / $NCUT
@ CUT_INDEX = $PROCESS % $NCUT

set SCRIPT_DIR = `dirname "$0"`
cd "$SCRIPT_DIR"
set SCRIPT_DIR = "$cwd"

# Create one common, stable file list if it does not already exist.
set FILE_LIST = ${SCRIPT_DIR}/input_root_files.list

if ( ! -e $FILE_LIST ) then
  set TMP_LIST = ${FILE_LIST}.$$
  ls -1tr ${INPUT_DIR}/*.root >! $TMP_LIST
  mv $TMP_LIST $FILE_LIST
endif

set NFILE = `wc -l < $FILE_LIST`

if ( $FILE_INDEX >= $NFILE ) then
  echo "ERROR: FILE_INDEX=$FILE_INDEX exceeds available files."
  exit 1
endif

@ LINE_NUMBER = $FILE_INDEX + 1
set INPUT_FILE = `sed -n "${LINE_NUMBER}p" $FILE_LIST`

if ( "$INPUT_FILE" == "" ) then
  echo "ERROR: failed to select input file."
  exit 1
endif

set NAME = `basename $INPUT_FILE`
set RUNNO = $NAME:r

set MACRO = get_Ntag_uncorr_cut${CUT_INDEX}.C
set LIB = ${SCRIPT_DIR}/get_Ntag_uncorr_cut${CUT_INDEX}_C.so
set FUNCTION = get_Ntag_uncorr_cut${CUT_INDEX}
set OUTDIR = ${SCRIPT_DIR}/output${CUT_INDEX}
set OUTPUT_FILE = ${OUTDIR}/first_TTree_${RUNNO}.root

echo "Process    : $PROCESS"
echo "File index : $FILE_INDEX"
echo "Cut index  : $CUT_INDEX"
echo "Input file : $INPUT_FILE"
echo "Run number : $RUNNO"
echo "Output     : $OUTPUT_FILE"

if ( ! -e $MACRO ) then
  echo "ERROR: missing $MACRO"
  exit 1
endif

# Shared ACLiC compile lock. Only the first job compiles all 13 macros.
set LOCKDIR = ${SCRIPT_DIR}/.aclic_compile_lock
set DONEFILE = ${SCRIPT_DIR}/.aclic_compile_done
set FAILFILE = ${SCRIPT_DIR}/.aclic_compile_failed

if ( ! -e $DONEFILE ) then
  mkdir $LOCKDIR >& /dev/null

  if ( $status == 0 ) then
    echo "This job acquired the ACLiC compilation lock."
    rm -f $FAILFILE

    set ICUT = 0
    while ( $ICUT < $NCUT )
      set CMACRO = get_Ntag_uncorr_cut${ICUT}.C
      set CLIB = get_Ntag_uncorr_cut${ICUT}_C.so

      if ( ! -e $CMACRO ) then
        echo "ERROR: missing $CMACRO"
        touch $FAILFILE
        rmdir $LOCKDIR
        exit 1
      endif

      if ( ! -e $CLIB ) then
        echo "Compiling $CMACRO"

        rm -f get_Ntag_uncorr_cut${ICUT}_C.so
        rm -f get_Ntag_uncorr_cut${ICUT}_C.d
        rm -f get_Ntag_uncorr_cut${ICUT}_C_ACLiC_*

        root -l -b << EOF
gSystem->Load("/direct/phenix+u/tongzhouguo/install/lib/libDileptonAnalysisEvent");
gSystem->Load("/direct/phenix+u/tongzhouguo/install/lib/libDileptonAnalysisReco");
.L ${CMACRO}+
.q
EOF

        if ( $status != 0 ) then
          echo "ERROR: ROOT compilation command failed for $CMACRO"
          touch $FAILFILE
          rmdir $LOCKDIR
          exit 1
        endif

        if ( ! -e $CLIB ) then
          echo "ERROR: compiled library was not created for $CMACRO"
          touch $FAILFILE
          rmdir $LOCKDIR
          exit 1
        endif
      endif

      @ ICUT++
    end

    touch $DONEFILE
    rmdir $LOCKDIR
    echo "All 13 libraries compiled."
  else
    echo "Another job is compiling. Waiting..."

    set WAIT_COUNT = 0
    while ( ! -e $DONEFILE )
      if ( -e $FAILFILE ) then
        echo "ERROR: shared compilation failed."
        exit 1
      endif

      sleep 10
      @ WAIT_COUNT++

      if ( $WAIT_COUNT >= 180 ) then
        echo "ERROR: timed out waiting for compilation."
        exit 1
      endif
    end
  endif
endif

if ( ! -e $LIB ) then
  echo "ERROR: missing compiled library $LIB"
  exit 1
endif

mkdir -p $OUTDIR

if ( -e $OUTPUT_FILE ) then
  echo "Output already exists; skipping."
  exit 0
endif

root -l -b << EOF
gSystem->Load("/direct/phenix+u/tongzhouguo/install/lib/libDileptonAnalysisEvent");
gSystem->Load("/direct/phenix+u/tongzhouguo/install/lib/libDileptonAnalysisReco");
gSystem->Load("${LIB}");
${FUNCTION}("${INPUT_FILE}","${OUTPUT_FILE}","${RUNNO}",${SYSTEM},${MODE});
.q
EOF

if ( $status != 0 ) then
  echo "ERROR: ROOT failed for process $PROCESS"
  exit 1
endif

if ( ! -e $OUTPUT_FILE ) then
  echo "ERROR: output file was not created."
  exit 1
endif

echo "Completed run $RUNNO, cut $CUT_INDEX."
