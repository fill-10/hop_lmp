# vmd 
proc calc_ratio {logfile sel_kw1 sel_kw2} {
    set output [open $logfile w]
    set n [molinfo top get numframes]
    puts "number of frames $n"
    for {set i 0} {$i<$n} {incr i} {
        molinfo top set frame $i
        set sel1 [atomselect top $sel_kw1]
        set sel2 [atomselect top $sel_kw2]
        set num_sel1 [$sel1 num]
        set num_sel2 [$sel2 num]
        set res [ expr double($num_sel1) / $num_sel2 ]
        puts $output "$res $num_sel1 $num_sel2"
    }
    sleep 2
    close $output
}

proc main {trajfile } {
    mol new $trajfile waitfor all
    package require pbctools   
    pbc wrap -all

    set kw1  "resname THF and same residue as within 4 of resname NDC NTE ACT"
    set kw2  "resname SOL and same residue as within 4 of resname NDC NTE ACT"
    set log  "ratio_thf_w_0-4.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 8 of resname NDC NTE ACT) and (not within 4 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 8 of resname NDC NTE ACT) and (not within 4 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_4-8.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 12 of resname NDC NTE ACT) and (not within 8 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 12 of resname NDC NTE ACT) and (not within 8 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_8-12.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 16 of resname NDC NTE ACT) and (not within 12 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 16 of resname NDC NTE ACT) and (not within 12 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_12-16.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 20 of resname NDC NTE ACT) and (not within 16 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 20 of resname NDC NTE ACT) and (not within 16 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_16-20.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 24 of resname NDC NTE ACT) and (not within 20 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 24 of resname NDC NTE ACT) and (not within 20 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_20-24.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 28 of resname NDC NTE ACT) and (not within 24 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 28 of resname NDC NTE ACT) and (not within 24 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_24-28.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 32 of resname NDC NTE ACT) and (not within 28 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 32 of resname NDC NTE ACT) and (not within 28 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_28-32.txt" 
    calc_ratio $log $kw1 $kw2

    set kw1  "same residue as (resname THF and (within 36 of resname NDC NTE ACT) and (not within 32 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (within 36 of resname NDC NTE ACT) and (not within 32 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_32-36.txt" 
    calc_ratio $log $kw1 $kw2


    set kw1  "same residue as (resname THF and (not within 36 of resname NDC NTE ACT))"
    set kw2  "same residue as (resname SOL and (not within 36 of resname NDC NTE ACT))"
    set log  "ratio_thf_w_36-inf.txt" 
    calc_ratio $log $kw1 $kw2

    mol delete top
}

main "trj_P3.gro"

quit
