
dm "cle log; cle out; " ;

ods _all_ close;
* ods listing;
ods html;

data probs;
    array p[2] _temporary_ ;
	p[1] = 2/3 ;
	p[2] = 1/3 ;

	do N=33,48 ;

   array thresh[30] _temporary_ (1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30);
   array gap_le[30];
	
   do k = 11 to dim(thresh);
        gap_le[k] = 0;
   end;

do LY = 0 to N;
            PL = N - LY ;
                comb = fact(N)/(fact(LY)*fact(PL));
                prob = comb * (p[1]**LY) * (p[2]**PL) * 100;

                gap = abs(LY - PL);
               do k = 11 to dim(thresh);
                  if gap <= thresh[k] then gap_le[k] + prob;
               end;

			*output; ** for check total 100%;
        end;
    output;
    end;
run;

proc print data=probs;
 var N  gap_le11- gap_le22
  ;
run;

** for check total 100%;
/*
proc univariate data=probs;
var prob;
by N ;
run;
*/
