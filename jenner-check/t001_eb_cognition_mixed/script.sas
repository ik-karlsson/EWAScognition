/***********************************************************************************************
Name: EB_cognition_all_20180320
Purpose: Create empirical bayes (EB) estimates for cognitive domains in SATSA
Study: EWAS of cognition

Created by Ida Karlsson (IK)
Department of Medical Epidemiology and Biostatistics (MEB) 
Karolinska Institutet, Stockholm, Sweden

   	Created: 	20180320 by Ida Karlsson (IK), based on code by Malin Ericsson
	Updated: 	20191014 by IK - Add IPT10 data. Split memory into Thurstone and digit span. 
				20191216 by IK - Convert memory (Thurstone and digit span) to T-scores.

  	SAS v9.4

************************************************************************************************/
/**************************************** 1. LIBNAMES ******************************************/
/***********************************************************************************************/

/* libname resp supplied by autoexec.sas */
/* libname raw_cog supplied by autoexec.sas */
/* libname eb_cog supplied by autoexec.sas */

/***********************************************************************************************/
/********************************** 2. XXXXXXXXXXXXXXXXXXX *************************************/
/***********************************************************************************************/

data resp0917; set resp.resp0917;
keep twinnr sex pairid;
run;

/* NOTE! Individuals who were under 50 were omitted when calculating the factor scores. Will do
   the same for thurstone and digit span */
data SATSA_cog_pre; 
	merge raw_cog.cogfac_1to10_10jul19 (in=a)
		  resp0917 (in=b);
	by twinnr;
	if a and b;

	if not50_i1=1 then do;
		thur_z1=.;
		dgsp_z1=.;
	end;
	if not50_i2=1 then do;
		thur_z1=.;
		dgsp_z1=.;
	end;
	if not50_i3=1 then do;
		thur_z1=.;
		dgsp_z1=.;
	end;

	esex=sex-1.5; 
	dsex=sex-1;

		ARRAY tmt (m) thur_z1-thur_z10;
		ARRAY tmd (m) dgsp_z1-dgsp_z10;
		ARRAY tv (m) tverb1-tverb10;
		ARRAY tsd (m) tsped1-tsped10;
		ARRAY tsp (m) tspat1-tspat10;
		Array tpc (m) tpcom1-tpcom10;
		ARRAY dm (m) dem1 dem2 dem3 dem4 dem5 dem6 dem7 dem8 dem9 dem10;
		ARRAY ag (m) iage1 iage2 iage3 iage4 iage5 iage6 iage7 iage8 iage9 iage10;
		do m=1 to 10;
		 tmemot_pre= tmt;
		 tmemod_pre= tmd;
		 tverb= tv;
		 tsped= tsd;
		 tspat= tsp;
		 tpcom=tpc;

		 dem=dm;
		 age = ag;


	
		 /*age variables*/
		  
                 cage75 = ag-75;      
                 cagesq75 = cage75**2;  

				 cage70 = ag-70;      
                 cagesq70 = cage70**2;  
 
                 cage65 = ag-65;      
                 cagesq65 = cage65**2; 


		 /*spline*/
		 cageA75 = cage75; if cage75 gt 0 then cageA75=0; 
 		 cageB75 = cage75; if cage75 lt 0 and cage75 ne . then cageB75=0;

		 cageA70 = cage70; if cage70 gt 0 then cageA70=0; 
 		 cageB70 = cage70; if cage70 lt 0 and cage70 ne . then cageB70=0;

		 cageA65 = cage65; if cage65 gt 0 then cageA65=0; 
 		 cageB65 = cage65; if cage65 lt 0 and cage65 ne . then cageB65=0;


		OUTPUT;
		END;

keep twinnr pairid sex esex dsex dem przygup 
tmemot_pre tmemod_pre tverb tsped tspat tpcom age 
cage75 cagesq75 cage70 cagesq70 cage65 cagesq65 cageA70 cageB70  cageA65 cageB65;
run;

/* Drop those missing across all domains */
/* NOTE! Not including the memory domains since those are less "cleaned" wrt to dementa */
/* Convert Thurstone and digit span to T-scores */
data SATSA_cog;
	set SATSA_cog_pre;
		tmemot=(tmemot_pre*10)+50; 
		tmemod=(tmemod_pre*10)+50; 
		if tverb =. and tsped =. and tspat =. and tpcom =. then delete;
	drop tmemot_pre tmemod_pre;
run;
*n=3836;
