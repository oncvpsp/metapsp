#!/bin/sh

#copies the pseudopotential files of the run <prefix> (<prefix>.out)
#command line argument 1 is <prefix> (e.g. Si_m for a runm.sh run of Si.dat)
#commmand line argument 2 is the subdirectory of the user's home
#directory where the psp is to be written as <prefix>.oncvpsp.<type>
#where <type> is psp8, upf or psml.
#
#Runs with the option -o <prefix> (runm.sh, runmsr.sh) write the files
#<prefix>.psp8, <prefix>.upf, <prefix>.psml: they are copied.  Otherwise
#(older outputs, runs without -o) the blocks are extracted from <prefix>.out.

OUTFILE=$1.out

for TYPE in psp8 upf psml
do
	PSPFILE=~/$2/$1.oncvpsp.$TYPE
	if [ -f $1.$TYPE ]
		then
		cp $1.$TYPE $PSPFILE
		echo "$PSPFILE written"
		continue
	fi
	case $TYPE in
	psp8) grep -q '^Begin PSPCODE8' $OUTFILE || continue
	      awk 'BEGIN{out=0};/END_PSP/{out=0}; \
		{if(out == 1) {print}};/PSPCODE8/{out=1}' $OUTFILE >$PSPFILE ;;
	upf)  grep -q '^Begin PSP_UPF' $OUTFILE || continue
	      awk 'BEGIN{out=0};/END_PSP/{out=0}; \
		{if(out == 1) {print}};/PSP_UPF/{out=1}' $OUTFILE >$PSPFILE ;;
	psml) grep -q '^<?xml' $OUTFILE || continue
	      awk '/^<\?xml/{p=1} p{print} /<\/psml>/{p=0}' $OUTFILE >$PSPFILE ;;
	esac
	echo "$PSPFILE written"
done
