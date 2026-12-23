echo
echo "usage: \"do_script.sh  job.sh  JOB_ID  \""
echo

if [ "$#" -ne 2 ]; then
  echo "unknown options. EXIT THE PROGRAM"
  exit 1
fi

file="$1"
fJOBID="$2"

last_line=$(tail -n 1 "${fJOBID}")
col1=$(awk '{print $1}' <<< "${last_line}")
col4=$(awk '{print $4}' <<< "${last_line}")

if [[ "${col1}" =~ ^[0-9]+$ ]]; then
    JOBID="${col1}"
elif [[ "${col4}" =~ ^[0-9]+$ ]]; then
    JOBID="${col4}"
else
    echo "Error: Could not parse JOBID from ${fJOBID}" >&2
    exit 1
fi

scancel  $JOBID 

bank1="wbronze"
#bank2="tun2dmat"
bank2="ecopper"

sed -i 's/'"$bank1"'/'"$bank2"'/g' $file 
sbatch  $file  &> $fJOBID
