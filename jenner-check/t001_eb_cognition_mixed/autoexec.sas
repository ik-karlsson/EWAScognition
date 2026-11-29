options obs=100; /* cap input rows for the captured run */

/* Stand-in for the SATSA input tables the script reads from Z:\ and P:\
   (not part of the repository): 40 twins, up to 10 waves, deterministic values. */
libname resp '.';
libname raw_cog '.';
libname eb_cog '.';

data resp.resp0917;
  do twinnr=1 to 40;
    pairid=ceil(twinnr/2);
    sex=1+mod(pairid,2);
    output;
  end;
run;

data raw_cog.cogfac_1to10_10jul19;
  array thur_z(10) thur_z1-thur_z10;
  array dgsp_z(10) dgsp_z1-dgsp_z10;
  array tverb(10) tverb1-tverb10;
  array tsped(10) tsped1-tsped10;
  array tspat(10) tspat1-tspat10;
  array tpcom(10) tpcom1-tpcom10;
  array dem(10)   dem1-dem10;
  array iage(10)  iage1-iage10;
  do twinnr=1 to 40;
    not50_i1=0; not50_i2=0; not50_i3=0;
    u=mod(twinnr*37,17)-8;
    do m=1 to 5;
      iage(m)=52+mod(twinnr,9)+(m-1)*3.5;
      a=iage(m)-65;
      v=mod(twinnr*13+m*7,11)-5;
      tverb(m)=50+u*0.8-0.25*a-0.012*a*a+v*0.7;
      tsped(m)=50+u*0.7-0.40*a-0.015*a*a+mod(twinnr*5+m*3,9)-4;
      tspat(m)=50+u*0.6-0.30*a-0.010*a*a+mod(twinnr*3+m*5,7)-3;
      tpcom(m)=50+u*0.9-0.30*a-0.010*a*a+mod(twinnr*11+m,5)-2;
      thur_z(m)=(u*0.1)-0.02*a+(mod(twinnr*7+m*2,5)-2)*0.15;
      dgsp_z(m)=(u*0.08)-0.01*a+(mod(twinnr*9+m,7)-3)*0.12;
      dem(m)=0;
    end;
    do m=6 to 10;
      iage(m)=.; tverb(m)=.; tsped(m)=.; tspat(m)=.; tpcom(m)=.;
      thur_z(m)=.; dgsp_z(m)=.; dem(m)=.;
    end;
    output;
  end;
  drop m u a v;
run;
