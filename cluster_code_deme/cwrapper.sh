#!/bin/bash

export MALLOC_CHECK_=2

i=$1
i=$((i+1))
x=$(sed "${i}q;d" parameters.in | awk '{print $1}')
y=$(sed "${i}q;d" parameters.in | awk '{print $2}')
s=$(sed "${i}q;d" parameters.in | awk '{print $3}')
z=$(sed "${i}q;d" parameters.in | awk '{print $4}')

mkdir results

./main $s $z 1000 $x $y -5 0.0001 5 0.0001