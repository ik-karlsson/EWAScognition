/* Modify variables */
data meth_adata2;
	set meth_adata;
	sex_b=sex-1;
	if smoke in(1,2) then smoke_b=0;
	else if smoke=3 then smoke_b=1;
	/* Drop if missing the outcome(s) */
	if qI70_tverb=. and qL70_tverb=. and qQ70_tverb=. then delete;
run;

/* Transpose to just one M-value column to use in the by statement */
data adata_t;
set meth_adata2;
array meth(8) cg17662953--cg11828983;
array p_meth(8) pairm_cg17662953--pairm_cg11828983;
array dp_meth(8) depm_cg17662953--depm_cg11828983;
do i = 1 to dim(meth);
    CpG = vname(meth(i)); 
    pairm_CpG = p_meth(i);
	depm_CpG = dp_meth(i);
    output;
end;
drop cg17662953--depm_cg11828983;
proc sort data=adata_t;
	by CpG twinnr;
run;
