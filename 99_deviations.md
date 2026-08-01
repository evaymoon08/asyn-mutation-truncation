Deviations

Protocol pp. 9-10
    Ran following scripts instead
        cd /Users/evamoon/Desktop/asyn_project/01_constructs
        FOLDX=/Applications/foldxproMacOsSilicon/foldxpro20261231
        mkdir -p WT_full A53T_full
        printf 'AA53T;\n' > individual_list.txt
        python3 -c 'import json;print("\n".join(json.load(open("../00_ensemble/selection.json"))["selected"]))' \
        | while IFS= read -r f; do
            c="${f%.pdb}"
            echo "=== $c ==="
            cp "../00_ensemble/conformers/$f" . || continue
            "$FOLDX" --command=RepairPDB --pdb="$f" --output-dir=. >/dev/null || { echo "REPAIR FAILED: $c"; continue; }
            "$FOLDX" --command=BuildModel --pdb="${c}_Repair.pdb" \
            --mutant-file=individual_list.txt --numberOfRuns=1 --output-dir=. >/dev/null || { echo "BUILD FAILED: $c"; continue; }
            mv "${c}_Repair_1.pdb"    "A53T_full/asyn_A53T_full_${c}.pdb"
            mv "WT_${c}_Repair_1.pdb" "WT_full/asyn_WT_full_${c}.pdb"
        done
        echo "WT: $(ls WT_full | wc -l)  A53T: $(ls A53T_full | wc -l)  (expect 24 each)"
        ---
        cd /Users/evamoon/Desktop/asyn_project && python3 - <<'EOF'
        import glob
        def res53(p):
            for l in open(p):
                if l.startswith("ATOM") and l[12:16]==" CA " and int(l[22:26])==53: return l[17:20]
        for w in sorted(glob.glob("01_constructs/WT_full/*.pdb")):
            m = w.replace("WT_full/asyn_WT_full_", "A53T_full/asyn_A53T_full_")
            print(f"{w.split('/')[-1]:<34} WT:{res53(w)} A53T:{res53(m)}")
        EOF

Protocol pp. 12-13
    A3D: Ran following script instead
        cd /Users/evamoon/Desktop/asyn_project
        for C in WT_full A53T_full WT_1-103 A53T_1-103; do
        python3 a3d_batch.py submit --indir 01_constructs/$C --outdir 02_predictions/jobs_$C
        done

        cd /Users/evamoon/Desktop/asyn_project
        for C in WT_full A53T_full WT_1-103 A53T_1-103; do
        python3 a3d_batch.py collect --outdir 02_predictions/jobs_$C --csv 02_predictions/A3D_$C.csv
        done
        
    A4D:
        24 conformers -> stride 3 -> 8 kept
        : c0001, c0073, c0145, c0217, c0289, c0361, c0433, c0505

        A4D REST upload endpoint returns HTTP 400 server-side (documented example and empty-options request both fail; A3D control succeeds); submission done manually via web form; conformer count reduced to 8 by pre-registered stride; pH 7.5 substituted for 7.4 as 7.4 is not on the server grid. (A4D returns a pH series on a 4.0–9.0 grid at 0.5 steps; 7.4 is not available; 7.5 adopted as the upper comparison point)

        Collected the jobs with following script
            cd /Users/evamoon/Desktop/asyn_project
            python3 - <<'EOF'
            import a3d_batch as a3d
            for C in ["WT_full","A53T_full","WT_1-103","A53T_1-103"]:
                a3d.manifest_from_csv("02_predictions/a4d_submissions.csv",
                                    f"02_predictions/jobs_a4d_{C}", construct=C)
                a3d.collect_a4d(f"02_predictions/jobs_a4d_{C}",
                                f"02_predictions/A4D_{C}.csv")
            EOF

Protocol p. 14
    CamSol run in intrinsic (sequence) mode at pH 5, 7, 8. The CamSol-pH IPC pKa correction is unavailable — server-side TensorFlow/protobuf incompatibility in the IPC predictor (FileNotFoundError on ipc/output.csv); subsequent attempts also failed. The runs used are pH-responsive: profiles differ between pH 5 and 7 exclusively at residues 47-54 around His50, the only group titrating in that range. pH 7 and pH 8 outputs are byte-identical, so pH 7 is an exact rather than approximate stand-in for the protocol's pH 7.4.