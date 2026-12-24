echo
echo "usage: \"do_script.sh  OUTCAR \""
echo

if [ "$#" -ne 1 ]; then
  echo "unknown options. EXIT THE PROGRAM"
  exit 1
fi

OUTCAR=$1

grep -e "vol" -e "in kB" -e "free  energy" $OUTCAR
