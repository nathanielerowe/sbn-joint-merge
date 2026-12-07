# Gumple DataMC templates (ANL)

`run_datamc_sidebands.sh` reads these by default: one MC and one data template per detector and
run, for each Gumple selection, with `BRANCH` / `BINS` placeholders and ANL (Aurora) file paths:

    GUMP/     sbnd_bash_rwt_GUMP.xml     sbnd_data_bash_GUMP.xml
              icarus2_bash_rwt_GUMP.xml  icarus_data2_bash_GUMP.xml
              icarus4_bash_rwt_GUMP.xml  icarus4_data_bash_GUMP.xml
    MAPLEMP/  the same, *_MAPLEMP.xml

They are cafpyana's rendered DataMC templates (`autoxml/rend_it_all.sh`), with the Fermilab file
paths replaced by the Aurora copy of the same files. To create or refresh them from a rendering that
was copied to Aurora, e.g. next to the sBruce files:

    SB=/flare/neutrinoGPU/SBN_PROfit/sBruce/Nov17/sbn-rewgted-28
    for s in GUMP MAPLEMP; do
        mkdir -p $s
        for f in $SB/$s/*bash*_$s.xml; do
            sed "s#/exp/sbnd/data/users/nrowe/sbn-rewgted-28#$SB#g" "$f" > $s/$(basename "$f")
        done
    done
    grep -v "^\s*<!--" */*.xml | grep "/exp/"     # live Fermilab paths left: should print nothing

then commit them. Every MCFile and DetVar file path in them must exist on Aurora.
