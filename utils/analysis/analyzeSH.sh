#!/bin/bash

# Analyze ABIN surface-hopping or Ehrenfest trajectories in $folder/TRAJ.$i.
# If fetchabin.sh is on PATH, use it to update running jobs with a job.log.
# Output in $folder/ANALYSIS:
# energycons.dat - maximum energy jump and signed final energy drift (eV).
# populations.dat - SH active-state fractions or Ehrenfest mean electronic populations.
# elpop.dat - mean electronic populations and their standard deviations.
# alive.dat - number of trajectories contributing at each saved time.
# simulation_times.dat - final recorded time per trajectory in atomic units.

set -euo pipefail
export LC_ALL=C

#######SETUP#############
folder=TERAFOMO-128-SA3
isample=1
nsample=100
nstate=3
SKIPFOLDERS=( )  # Trajectory indices to exclude
##########END OF SETUP##########
outfolder=$folder/ANALYSIS
fs_per_au=0.02418884326505 # AUTOFS in src/constants.F90

if [[ ! -d $folder ]]; then
   echo "Folder $folder does not exist." >&2
   exit 1
fi
if [[ ! $nstate =~ ^[1-9][0-9]*$ ]]; then
   echo "Set nstate to the number of electronic states in pop.dat." >&2
   exit 1
fi

mkdir -p "$outfolder"
: > "$outfolder/pom.dat"
: > "$outfolder/pom2.dat"
: > "$outfolder/simulation_times.dat"
mean_populations=0

for ((i=isample; i<=nsample; i++)); do
   for excluded in "${SKIPFOLDERS[@]}"; do
      if [[ $excluded -eq $i ]]; then
         echo "Omitting trajectory $i"
         continue 2
      fi
   done

   dest=$folder/TRAJ.$i
   if [[ -f $dest/job.log && ! -e $dest/ERROR ]] &&
      ! grep -qs "Job finished" "$dest/output" "$dest/abin.out" &&
      command -v fetchabin.sh > /dev/null; then
      (cd "$dest" && fetchabin.sh > /dev/null) || echo "Could not update $dest" >&2
   fi

   if [[ ! -s $dest/pop.dat ]]; then
      echo "No population data for $dest. Skipping." >&2
      continue
   fi

   # Fortran omits the exponent letter when the exponent needs three digits.
   if ! rows=$(awk -v nstate="$nstate" -v fs_per_au="$fs_per_au" '
      BEGIN { number = "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([Ee][+-]?[0-9]+)?$" }
      /^[[:space:]]*#.*Sum-of-Populations/ { has_sum = 1 }
      /^[[:space:]]*#/ || /deltaE/ || NF == 0 { next }
      NF < nstate + 2 || (has_sum && NF != nstate + 3) { exit 1 }
      $1 !~ number || $2 !~ /^[0-9]+$/ || $2 < 1 || $2 > nstate { exit 1 }
      {
         $1 = sprintf("%.12g", $1 / fs_per_au)
         for (j = 3; j <= nstate + 2; j++) {
            sub(/[Dd]/, "E", $j)
            if ($j !~ /[Ee]/ && $j ~ /[0-9][+-][0-9]+$/) sub(/[+-][0-9]+$/, "E&", $j)
            if ($j !~ number) exit 1
         }
         print
      }
   ' "$dest/pop.dat"); then
      echo "Invalid population data in $dest/pop.dat. Check nstate=$nstate." >&2
      exit 1
   fi
   if [[ -z $rows ]]; then
      echo "No population rows for $dest. Skipping." >&2
      continue
   fi

   if grep -qs 'MostPopulatedState' "$dest/pop.dat"; then
      mean_populations=1
   fi
   printf '%s\n' "$rows" >> "$outfolder/pom.dat"

   if [[ -s $dest/energies.dat ]]; then
      awk -v traj="$i" -v times="$outfolder/simulation_times.dat" -v fs_per_au="$fs_per_au" '
         function abs(x) { return x < 0 ? -x : x }
         /^[[:space:]]*#/ || NF < 4 { next }
         {
            if (count++ == 0) first = $4
            else if (abs(previous - $4) > max_jump) max_jump = abs(previous - $4)
            previous = $4
            time = $1
         }
         END {
            if (count > 0) {
               print traj, 27.2114 * max_jump, 27.2114 * (first - previous)
               printf "%d %.12g\n", traj, time / fs_per_au >> times
            }
         }
      ' "$dest/energies.dat" >> "$outfolder/pom2.dat"
   fi
done

if [[ ! -s $outfolder/pom.dat ]]; then
   echo "No population data found in $folder." >&2
   exit 1
fi

printf '%s\n' '# Traj.no. Max_energy_jump[eV] FinalDrift[eV]' > "$outfolder/energycons.dat"
cat "$outfolder/pom2.dat" >> "$outfolder/energycons.dat"
awk '
   { for (i = 2; i <= 3; i++) { sum[i] += $i; sum2[i] += $i * $i } }
   END {
      if (NR == 0) exit
      print "# Column   Average    Std. deviation"
      for (i = 2; i <= 3; i++) {
         mean = sum[i] / NR
         var = sum2[i] / NR - mean^2
         print "#", i, mean, sqrt(var > 0 ? var : 0)
      }
   }
' "$outfolder/pom2.dat" >> "$outfolder/energycons.dat"

# Group trajectories by saved time so short runs and nwrite > 1 need no padding.
# For Ehrenfest, column 2 is the most populated state. Average the electronic
# populations. The last population column reports the approximate 95% margin.
sort -k1,1g "$outfolder/pom.dat" |
   awk -v nstate="$nstate" -v use_mean="$mean_populations" \
       -v electronic="$outfolder/elpop.dat" -v alive="$outfolder/alive.dat" '
   {
      if (NR == 1 || $1 + 0 != last_time) {
         times[++frame] = $1
         last_time = $1 + 0
      }
      count[frame]++
      occupied[$2,frame]++
      for (i = 1; i <= nstate; i++) {
         p = $(i + 2)
         sum[i,frame] += p
         sum2[i,frame] += p * p
      }
   }
   END {
      if (use_mean) print "# Time [a.u.] Mean electronic population   95% margin"
      else print "# Time [a.u.] Active-state fraction   95% margin"
      print "# Time [a.u.] Mean electronic population   Standard deviation" > electronic
      print "# Time [a.u.] Number of trajectories" > alive
      for (j = 1; j <= frame; j++) print times[j], count[j] >> alive
      for (i = 1; i <= nstate; i++) {
         for (j = 1; j <= frame; j++) {
            mean = sum[i,j] / count[j]
            var = sum2[i,j] / count[j] - mean^2
            if (var < 0) var = 0
            printf "%s %.10g %.10g\n", times[j], mean, sqrt(var) >> electronic
            if (use_mean) {
               printf "%s %.10g %.10g\n", times[j], mean, 1.96 * sqrt(var / count[j])
            } else {
               fraction = occupied[i,j] / count[j]
               printf "%s %.10g %.10g\n", times[j], fraction, 1.96 * sqrt(fraction * (1 - fraction) / count[j])
            }
         }
         printf "\n\n"
         printf "\n\n" >> electronic
      }
   }
' > "$outfolder/populations.dat"

end_time=$(awk 'END { print ($1 > 0) ? $1 : 1 }' "$outfolder/alive.dat")
echo "Analyzed populations in $outfolder."
cd "$outfolder"
# Make a plot, using also Standard errors
cat > gnuplot.in << EOF
set term png enhanced size 800,600
set output "populations.png"
set multiplot 
set size 1.0, 1.0 
set origin 0.0, 0.0
set tics nomirror

linewidth=3
linewidth2=1
set style line 1 lt 1 lc rgb "black"  lw linewidth
set style line 2 lt 1 lc rgb "red"    lw linewidth
set style line 3 lt 1 lc rgb "blue"   lw linewidth
set style line 4 lt 1 lc rgb "green"  lw linewidth
set style line 5 lt 2 lc rgb "yellow" lw linewidth
set style line 6 lt 2 lc rgb "orange" lw linewidth
set style line 7 lt 2 lc rgb "purple" lw linewidth
set style line 10 lt 1 lc rgb "black"  lw linewidth2
set style line 20 lt 1 lc rgb "red"    lw linewidth2
set style line 30 lt 1 lc rgb "blue"   lw linewidth2
set style line 40 lt 1 lc rgb "green"  lw linewidth2
set style line 50 lt 2 lc rgb "yellow" lw linewidth2
set style line 60 lt 2 lc rgb "orange" lw linewidth2
set style line 70 lt 2 lc rgb "purple" lw linewidth2

# MACRO definitions
set macros
PLT_ERR="every 100 using 1:2:3 with yerrorbars" 
PLT_POP="using 1:2 with lines"
KEY="at graph 0.96, graph"
posy=0.9
dy=0.05

set yrange [0:1]
set xrange [0:$end_time]
set ylabel font ",16" "Populations [ - ]" offset 2
set xlabel font ",16" "Time [a.u.]" offset 2
EOF
for((i=0;i<nstate;i++));do
   let ls=i+1
   let ls2=ls*10
cat >> gnuplot.in << EOF
unset key
plot "populations.dat" index $i @PLT_ERR ls $ls2
set key @KEY posy-$i*dy
plot "populations.dat" index $i @PLT_POP ls $ls t "S_$i"
EOF
done

if command -v gnuplot > /dev/null; then
   gnuplot gnuplot.in
else
   echo "gnuplot is unavailable. Plot data and gnuplot.in were written to $outfolder."
fi
