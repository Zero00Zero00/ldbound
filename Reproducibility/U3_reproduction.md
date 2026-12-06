# U3 source checksums and execution

The four source JSON files identify the derived V3 archive used in the analysis.

```text
c876334ab0f07b1784270c1be846a72d4c1d45782b0b925ac2a5bfc57d2dfde1  major2_mdd_loci.json
ec811818e138889913a176c1fb028405b88959a010e664a99709c0e2947694c0  major2_mdd_fits.json
905100c719c00868514ad6752b7482e8ae8000bfad3785115adf79316f6d5c59  onek1k_loci.json
5a81eeb75fe657074de92ae0c0c864ce72dfed8fe70b229925e25d23ad8bd31e  onek1k_fits.json
cc6ab26ea88b4eb70ff46d7f2c5defc8ae5fcbaf198698bbde3809d8748f87a3  protocol.json
cc853758b91d4537746070bef3b42adb875b38c7da94e78779da31e57dfc6a82  mdd_replayed_models.tar.gz
```

The following optional archive checks require provider-authorized data and the frozen R runners. FROZEN is the extracted directory containing the v20_hardcore_validation_20261202 archived inputs and scripts. AUDIT is the extracted audit_20261201 directory containing robust_source.json. Configure the archived Python preparation module for the locally authorized inputs.

- From the replay directory, use Rscript replay.R MDD FROZEN AUDIT and Rscript replay.R OneK1K FROZEN AUDIT to reconstruct the fits. Use python mdd_source_audit.py FROZEN to verify the MDD source and alternate references. If the major2_real_gwas_prepare module is elsewhere, pass its directory using --preparation-module-directory. Run Rscript replay.R MDD_nonFIN FROZEN AUDIT for the extra panels, then python score_u3.py FROZEN.
- Use python onek1k_published.py DATA_ONEK1K FROZEN, python public_metadata.py, python donor_metadata.py and python geo_link_audit.py to verify the published sources. DATA_ONEK1K is the provider-authorized OneK1K data directory.
- Use python onek1k_array_audit.py DATA_ONEK1K TARGET_IDS to stream the 1,104 array records, where TARGET_IDS is the archived onek1k_target_ids.txt. With the resulting intermediate summaries and mappings in the working directory, use python onek1k_crosswalk.py FROZEN to check the research-label linkage and matrix sensitivity. The scripts use NumPy and SciPy. The array audit also requires pigz and mawk.

Original research labels, genotype files and other restricted inputs are obtained under the applicable provider terms. The data supplied in this package contain the figures' aggregated results and scored outputs.
