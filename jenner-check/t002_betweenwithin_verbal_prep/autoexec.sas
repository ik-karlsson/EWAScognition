options obs=100; /* cap input rows for the captured run */

/* Stand-in for the tab-delimited CpG_followup_mval_70_tverb file the script imports from
   P:\ (not part of the repository): 30 twins in 15 pairs, 8 CpG sites, deterministic values. */
data meth_adata;
  length twinnr pairid sex smoke age chip 8
         qI70_tverb qI70_tverbse_inv qL70_tverb qL70_tverbse_inv qQ70_tverb qQ70_tverbse_inv 8
         cg17662953 cg00000001 cg00000002 cg00000003 cg00000004 cg00000005 cg00000006 cg11828983
         pairm_cg17662953 pairm_cg00000001 pairm_cg00000002 pairm_cg00000003 pairm_cg00000004
         pairm_cg00000005 pairm_cg00000006 pairm_cg11828983
         depm_cg17662953 depm_cg00000001 depm_cg00000002 depm_cg00000003 depm_cg00000004
         depm_cg00000005 depm_cg00000006 depm_cg11828983 8;
  array cg(8) cg17662953 cg00000001 cg00000002 cg00000003 cg00000004 cg00000005 cg00000006 cg11828983;
  array pm(8) pairm_cg17662953 pairm_cg00000001 pairm_cg00000002 pairm_cg00000003 pairm_cg00000004
              pairm_cg00000005 pairm_cg00000006 pairm_cg11828983;
  array dm(8) depm_cg17662953 depm_cg00000001 depm_cg00000002 depm_cg00000003 depm_cg00000004
              depm_cg00000005 depm_cg00000006 depm_cg11828983;
  do pairid=1 to 15;
    do k=1 to 2;
      twinnr=pairid*10+k;
      sex=1+mod(pairid,2);
      smoke=1+mod(twinnr,3);
      age=68+mod(twinnr,7);
      chip=1+mod(pairid,3);
      qI70_tverb=50+mod(twinnr*7,13)-6;  qI70_tverbse_inv=2+mod(twinnr,5)/4;
      qL70_tverb=-0.5+mod(twinnr*3,9)/10; qL70_tverbse_inv=3+mod(twinnr,4)/4;
      qQ70_tverb=-0.02+mod(twinnr*5,7)/100; qQ70_tverbse_inv=4+mod(twinnr,3)/4;
      do i=1 to 8;
        cg(i)=-1+mod(twinnr*i*11,17)/8;
        pm(i)=-1+mod(pairid*i*5,13)/6;
        dm(i)=cg(i)-pm(i);
      end;
      output;
    end;
  end;
  drop k i;
run;
