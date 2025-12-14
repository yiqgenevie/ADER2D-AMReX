#!/bin/bash
#!/bin/bash
# Name - Convergence.sh
# Purpose - Perform Convergence Study for ADER TR schemes
# ------------------------------------

##### Functions

WRITE_INPUTFILE()
{	
	PATHFOLDER=$(pwd)
	cd \..
	sed -i "/amr.n_cell/c\amr.n_cell = $1  $1  8" inputs
	sed -i "/par.ACCURACY/c\par.ACCURACY = $2" inputs
    
    cd $PATHFOLDER
}   

RUN_ADER_TR()
{   
	PATHFOLDER=$(pwd)
	rm -f Err_EULER_2D_ADER_TT.dat
	cd \..
	make
	mpiexec -n 6 ./main2d.gnu.MPI.ex inputs
	cd $PATHFOLDER
}	

READ_LERRS()
{
	local -n ref=$1
	index=0
	while read -r line; do
		[[ "$line" =~ ^#.*$ ]] && continue
		if [ ! -z "$line" ]; then
			ref[$index]="$line"
			index=$(($index+1))
		fi
	done < "Err_EULER_2D_ADER_TT.dat"
}

WRITE_LERRS()
{
	local lnumber=$1
	local Method=$2	
	local N=$3	
	local L1=$4
	local L2=$5
	local Linf=$6
	local Runtime=$7
	local OL1=$8
	local OL2=$9
	local OLinf=${10}
	local initindex=${11}
	local nrow=${12}
	
	if [ $initindex -eq 0 ]
	then	
	line="\multirow{$nrow}{*}{$Method} & $ $N \times $N $ & $ $Linf $ & $ $OLinf $ & $ $L1 $  & $ $OL1 $ & $ $L2 $ & $ $OL2 $ & $Runtime \\\ "
	else
		if [ $initindex -eq $(($nrow-1)) ]
		then
		line="& $ $N \times $N $ & $ $Linf $ & $ $OLinf $ & $ $L1 $  & $ $OL1 $ & $ $L2 $ & $ $OL2 $ & $Runtime \\\[3ex] \hline \\\ "
		else
		line="& $ $N \times $N $ & $ $Linf $ & $ $OLinf $ & $ $L1 $  & $ $OL1 $ & $ $L2 $ & $ $OL2 $ & $Runtime \\\ "
		fi
	fi
	printf '%s\n' H $lnumber i "$line" . wq | ed -s ConvergenceTable.txt
	
}
	
# MAIN  

#EXPORT PATHS

export PATHFOLDER=$(pwd)
export PATHC=$PATHFOLDER
export PATHO=$PATHFOLDER/Output

#CLEAR PREVIOUS CONVERGENCE TABLE

rm -f ConvergenceTable.txt

#COPY THE TEMPLATE OF THE LaTeX FILE FOR THE TABLE

cd $PATHO
cp TemplateTable.txt $PATHC/ConvergenceTable.txt

#SET STARTING LINE FOR WRITING IN THE TABLE

cd $PATHC
lineind=37
declare -a myarr
Ncycles=3

#CYCLE ON ACCURACY AND MESH SIZE
for M in 5
do
	initindex=0
	for N in 16 32 64 128
	do  
		WRITE_INPUTFILE $N $M 
		RUN_ADER_TR
		READ_LERRS myarr
		L1=${myarr[0]}
		L2=${myarr[1]}
		Linf=${myarr[2]} 
		METHOD="ADER$M-TT"
		if [ $initindex -eq 0 ]
		then
			OL1="-"
		    OL2="-"
		    OLinf="-"		
	    else
			OL1=$(echo   "scale=4; l($L1old/$L1)/l(2)" | bc -l)
			OL2=$(echo   "scale=4; l($L2old/$L2)/l(2)" | bc -l)
			OLinf=$(echo "scale=4; l($Linfold/$Linf)/l(2)" | bc -l)	    
		fi
		L1old=$L1
		L2old=$L2
		Linfold=$Linf
		Run=${myarr[3]} 
		WRITE_LERRS $lineind $METHOD $N $L1 $L2 $Linf $Run $OL1 $OL2 $OLinf	$initindex $Ncycles		
		lineind=$(($lineind+1))
		initindex=$(($initindex+1))			
	done
done

#COPY THE TABLE IN OUTPUT AFTER CLEANING THE FOLDER
cd $PATHO
find . -type f -name ConveregenceTableFinal.\* -exec rm {} \;
cd $PATHC
cp ConvergenceTable.txt $PATHO/ConveregenceTableFinal.tex 
rm Err_EULER_2D_ADER_TT.dat

#CREATE AND OPEN THE LATEX FILE 
cd $PATHO
pdflatex ConveregenceTableFinal.tex	
xdg-open ConveregenceTableFinal.pdf
