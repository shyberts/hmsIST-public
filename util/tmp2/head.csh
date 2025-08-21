set N = $1
set F = `echo $N | gawk '{ split($1,x,".") ; print "_"x[1]"_H"}'`
echo "#ifndef	 "$F
echo "#define	 "$F"	1"
