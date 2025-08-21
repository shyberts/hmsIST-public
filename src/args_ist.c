#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "copywright.h"
#include "args.h"
#include "args_ist.h"

static	char	*A[] = {"-in",		"s",	"",	"v",	"enter data from disk rather than from pipe",\
			"-out",		"s",	"",	"v",	"write out data to disk rather than to pipe",\
			"-sched",	"s",	"",	"v",	"file name containing sampling schedule",\
\
			"-vlist",	"s",	"",	"n",	"alternate way of entering sampling schedule",\
			"-format",	"s",	"phf",	"v",	"file format ( phf, dir_phf, padded_pipe, padded_direct )",\
			"-dim",		"i",	"1",	"v",	"number of dimensions to be reconstructed", \
			"-xN",		"i",	"0",	"v",	"final lenght of x-dim",\
\
			"-yN",		"i",	"0",	"v",	"final length of y-dim",\
			"-zN",		"i",	"0",	"v",	"final length of z-dim",\
			"-aN",		"i",	"0",	"v",	"final length of a-dim",\
			"-autoN",	"i",	"0",	"v",	"0= no auto setting of -xN, -yN, -zN ; 1= automatic setting of -xN, -yN, -zN based on schedule",\
			"-IST",		"s",	"D",	"v",	"D= Drori, S= Stern",\
			"-over",	"i",	"0",	"d",	"0= ensure all points from sampling file entered ; 1= override safety",\
			"-ref",		"i",	"0",	"v",	"0= first data point in each dimension is 0 ; 1= first data point in each dimension is 1",\
			"-autoRef",	"i",	"0",	"v",	"0= set by -ref; 1= together with -autoN, extract -ref from the schedule",\
\
			"-fft_partial",	"i",	"0",	"v",	"0= not patial, 1 = partial",\
			"-fixX",	"d",	"-999111",	"v",	"when partial, fix x-dim in ppm",\
			"-fixY",	"d",	"-999111",	"v",	"when partial, fix y-dim in ppm",\
			"-fixZ",	"d",	"-999111",	"v",	"when partial, fix z-dim in ppm",\
			"-fixA",	"d",	"-999111",	"v",	"when partial, fix a-dim in ppm",\
			"-method",	"i",	"0.0",	"d",	"0= magnitude (phase insensitive), 1 = absorptive (phase sensitive )",\
			"-intZF",	"i",	"1",	"v",	"number of internal ZF",
			"-def",		"d",	"1.0",	"d",	"scaling factor",\
			"-xc",		"d",	"1.0",	"v",	"correction of first point in x-dim",\
			"-yc",		"d",	"1.0",	"v",	"correction of first point in y-dim",\
			"-zc",		"d",	"1.0",	"v",	"correction of first point in z-dim",\
			"-ac",		"d",	"1.0",	"d",	"correction of first point in a-dim",\
			"-xp0",		"d",	"0.0",	"n",	"zero order phase correction x-dim",\
			"-yp0",		"d",	"0.0",	"n",	"zero order phase correction y-dim",\
			"-zp0",		"d",	"0.0",	"n",	"zero order phase correction z-dim",\
			"-ap0",		"d",	"0.0",	"n",	"zero order phase correction a-dim",\
			"-xp1",		"d",	"0.0",	"n",	"first order phase correction x-dim",\
			"-yp1",		"d",	"0.0",	"n",	"first order phase correction y-dim",\
			"-zp1",		"d",	"0.0",	"n",	"first order phase correction z-dim",\
			"-ap1",		"d",	"0.0",	"n",	"first order phase correction a-dim",\
			"-NUA",		"i",	"0",	"v",	"Multiple acqusition of same point: 0= averaging values ; 1= sum values",\
			"-swap",	"i",	"0",	"v",	"0= do not swap phases ; #### where #={0,1,2,3} for 2D, ######## where #={0,1,2,3,4,5,6,7} for 3D",\
			"-alt_neg",	"i",	"0",	"n",	"0= no alt/neg ; 1= do alt_neg (Bruker)",\
			"-ve",		"i",	"0",	"v",	"virtual echo: 0= off ; 1= 0/0 phase (no ZF, blocks -intZF)",\
\
			"-zero",	"i",	"1",	"n",	"0= set non-obtaind values from prev reconstruction ; 1= set non-obtained values to zero",\
			"-incr",	"i",	"0",	"v",	"0= do not override loop count of reconstructions ; 1= do override loop count of reconstructions",\
			"-i_mult",	"d",	"0.9",	"d",	"initial level multiplier",\
			"-e_mult",	"d",	"0.9",	"d",	"end level multiplier",\
			"-itr",		"i",	"400",	"v",	"number of iterations, -1 = to convergence",\
			"-xExt",	"i",	"0",	"n",	"number of kernel extensions =>0 in x",\
			"-yExt",	"i",	"0",	"n",	"number of kernel extensions =>0 in y",\
			"-zExt",	"i",	"0",	"n",	"number of kernel extensions =>0 in z",\
			"-aExt",	"i",	"0",	"n",	"number of kernel extensions =>0 in a",\
\
			"-verb",	"i",	"0",	"v",	"verbosoty level",\
			"-thresh",	"d",	"0.9",	"v",	"threshold level",\
			"-user",	"i",	"1",	"v",	"0= no storage of data in user fields ; 1= store number of dimensions, length of dimensions in user fields",\
			"-residual",	"s",	"",	"v",	"file name providing residual spectrum of the run; N.B. no file name indicate no file",\
			"-l2_residual",	"s",	"",	"v",	"file name providing residual values during the run; N.B. no file name indicate no file",\
			"-mlock",	"i",	"0",	"n",	"0= defualt ; 1= lock memory in RAM",\
			"-log",		"s",	"",	"v",	"file name for residual; N.B. no file name indicate no residual being written out",\
			"-help",	"x",	"",	"v",	"execute help",\
			"-develop",	"x",	"",	"v",	"developing options",\

			"-info",	"x",	"",	"v",	"shows info" };


int	arg_init(arg_t *arg)
{
	int	i = 0;

	arg_default( arg );

	arg->n = 58;
	arg->p = (void**) malloc( arg->n*sizeof(void*) );

	/* N.B.: the order has to agree with A above! */

	arg->p[i++] = (void*)  (arg->in_name);
	arg->p[i++] = (void*)  (arg->out_name);
	arg->p[i++] = (void*)  (arg->file_name);
	arg->p[i++] = (void*)  (arg->file_name);
	arg->p[i++] = (void*)  (arg->fileformat);
	arg->p[i++] = (void*) &(arg->dim);
	arg->p[i++] = (void*) &(arg->X_final);

	arg->p[i++] = (void*) &(arg->Y_final);
	arg->p[i++] = (void*) &(arg->Z_final);
	arg->p[i++] = (void*) &(arg->T_final);
	arg->p[i++] = (void*) &(arg->XYZ_auto);
	arg->p[i++] = (void*)  (arg->ISTtype);
	arg->p[i++] = (void*) &(arg->override_bounds);
	arg->p[i++] = (void*) &(arg->ref);
	arg->p[i++] = (void*) &(arg->auto_ref);

	arg->p[i++] = (void*) &(arg->fft_partial);
	arg->p[i++] = (void*) &(arg->fixX);
	arg->p[i++] = (void*) &(arg->fixY);
	arg->p[i++] = (void*) &(arg->fixZ);
	arg->p[i++] = (void*) &(arg->fixT);

	arg->p[i++] = (void*) &(arg->method);
	arg->p[i++] = (void*) &(arg->intZF);
	arg->p[i++] = (void*) &(arg->def);
	arg->p[i++] = (void*) &(arg->X_correct);
	arg->p[i++] = (void*) &(arg->Y_correct);
	arg->p[i++] = (void*) &(arg->Z_correct);
	arg->p[i++] = (void*) &(arg->T_correct);
	arg->p[i++] = (void*) &(arg->X_p0);
	arg->p[i++] = (void*) &(arg->Y_p0);
	arg->p[i++] = (void*) &(arg->Z_p0);
	arg->p[i++] = (void*) &(arg->T_p0);
	arg->p[i++] = (void*) &(arg->X_p1);
	arg->p[i++] = (void*) &(arg->Y_p1);
	arg->p[i++] = (void*) &(arg->Z_p1);
	arg->p[i++] = (void*) &(arg->T_p1);

	arg->p[i++] = (void*) &(arg->NUA);
	arg->p[i++] = (void*) &(arg->swap_phases);
	arg->p[i++] = (void*) &(arg->alt_neg);
	arg->p[i++] = (void*) &(arg->ve);

	arg->p[i++] = (void*) &(arg->start_zero);
	arg->p[i++] = (void*) &(arg->override_incr);
	arg->p[i++] = (void*) &(arg->i_mult);
	arg->p[i++] = (void*) &(arg->e_mult);
	arg->p[i++] = (void*) &(arg->itr);
	arg->p[i++] = (void*) &(arg->xExt);
	arg->p[i++] = (void*) &(arg->yExt);
	arg->p[i++] = (void*) &(arg->zExt);
	arg->p[i++] = (void*) &(arg->tExt);

	arg->p[i++] = (void*) &(arg->verb);
	arg->p[i++] = (void*) &(arg->mult);
	arg->p[i++] = (void*) &(arg->user);
	arg->p[i++] = (void*)  (arg->residual_name);
	arg->p[i++] = (void*)  (arg->l2_residual_name);
	arg->p[i++] = (void*) &(arg->mlock);
	arg->p[i++] = (void*)  (arg->log_name);
	arg->p[i++] = (void*) &(arg->help);
	arg->p[i++] = (void*) &(arg->develop);
	arg->p[i++] = (void*) &(arg->info);

	if ( i != arg->n ) fprintf(stderr, "SYSTEM error, #args (%d) != arg->n (%d)\n", i, arg->n ), exit( -1 );

	for ( i = 0 ; i < arg->n ; i++ ) {
		switch ( A[5*i+1][0] ) {
			case	'i' :	*((int*) arg->p[i]) = (int) atoi( A[5*i+2] ); break;
			case	'l' :	*((long*) arg->p[i]) =  (long) atoi( A[5*i+2] ); break;
			case	'f' :	*((float*) arg->p[i]) =  (float) atof( A[5*i+2] ); break;
			case	'd' :	*((double*) arg->p[i]) =  (double) atof( A[5*i+2] ); break;
			case	'e' :	*((double*) arg->p[i]) =  (double) atof( A[5*i+2] ); break;
			case	's' :	strcpy( ((char*) arg->p[i]), A[5*i+2] ); break;
			case	'x' :	break;
		}
	}

	return ( 0 );
}

int	arg_help(arg_t *arg, FILE *fp, exit_t do_exit, char* argv0)
{
	int	i = 0;	

	if ( argv0 ) {
		fprintf( fp, INFO1 ); fprintf( fp, "\n\n" );
		fprintf( fp, "do %s -info for more information\n", argv0 );
	}

	fprintf( fp, "\n%8s [%s]\t(%s)\t%s\n\n", "argument", "def", "curr", "description" ); 
	for ( i = 0 ; i < arg->n ; i++ ) {
		switch ( A[5*i+1][0] ) {
			case	'i' : if ( A[5*i+3][0] == 'v' ) fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[5*i+0], A[5*i+2],(int) *((int*)arg->p[i]), A[5*i+4] ); break;
			case	'l' : if ( A[5*i+3][0] == 'v' ) fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[5*i+0], A[5*i+2], (int) *((long*)arg->p[i]), A[5*i+4] ); break;
			case	'f' : if ( A[5*i+3][0] == 'v' ) fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[5*i+0], A[5*i+2], (float) *((float*)arg->p[i]), A[5*i+4] ); break;
			case	'd' : if ( A[5*i+3][0] == 'v' ) fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[5*i+0], A[5*i+2], (float) *((double*)arg->p[i]), A[5*i+4] ); break;
			case	'e' : if ( A[5*i+3][0] == 'v' ) fprintf( fp, "%8s [%s]\t(%e)\t%s\n", A[5*i+0], A[5*i+2], (float) *((double*)arg->p[i]), A[5*i+4] ); break;
			case	's' : if ( A[5*i+3][0] == 'v' ) fprintf( fp, "%8s [%s]\t(%s)\t%s\n", A[5*i+0], A[5*i+2], (char*)  (arg->p[i]), A[5*i+4] ); break;
			case	'x' : if ( A[5*i+3][0] == 'v' ) fprintf( fp, "%8s \t\t%s\n", A[5*i+0], A[5*i+4] ); break;
		}
	}

	if ( do_exit ) exit( do_exit );

	return( 0 );
}

int	arg_develop(arg_t *arg, FILE *fp, exit_t do_exit, char* argv0)
{
	int	i = 0;	

	if ( argv0 ) {
		fprintf( fp, INFO1 ); fprintf( fp, "\n\n" );
		fprintf( fp, "do %s -info for more information\n", argv0 );
	}

	fprintf( fp, "\n%8s [%s]\t(%s)\t%s\n\n", "argument", "def", "curr", "description" ); 
	for ( i = 0 ; i < arg->n ; i++ ) {
		switch ( A[5*i+1][0] ) {
			case	'i' : if ( A[5*i+3][0] == 'd' ) fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[5*i+0], A[5*i+2],(int) *((int*)arg->p[i]), A[5*i+4] ); break;
			case	'l' : if ( A[5*i+3][0] == 'd' ) fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[5*i+0], A[5*i+2], (int) *((long*)arg->p[i]), A[5*i+4] ); break;
			case	'f' : if ( A[5*i+3][0] == 'd' ) fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[5*i+0], A[5*i+2], (float) *((float*)arg->p[i]), A[5*i+4] ); break;
			case	'd' : if ( A[5*i+3][0] == 'd' ) fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[5*i+0], A[5*i+2], (float) *((double*)arg->p[i]), A[5*i+4] ); break;
			case	'e' : if ( A[5*i+3][0] == 'd' ) fprintf( fp, "%8s [%s]\t(%e)\t%s\n", A[5*i+0], A[5*i+2], (float) *((double*)arg->p[i]), A[5*i+4] ); break;
			case	's' : if ( A[5*i+3][0] == 'd' ) fprintf( fp, "%8s [%s]\t(%s)\t%s\n", A[5*i+0], A[5*i+2], (char*)  (arg->p[i]), A[5*i+4] ); break;
			case	'x' : if ( A[5*i+3][0] == 'd' ) fprintf( fp, "%8s \t\t%s\n", A[5*i+0], A[5*i+4] ); break;
		}
	}

	if ( do_exit ) exit( do_exit );

	return( 0 );
}

int	arg_eval(arg_t *arg)
{
	exit_t	do_exit = NO_EXIT;

	if ( !strcmp(arg->file_name, "" ) ) {
		fprintf( stderr, "must provide a file name for -sched!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->XYZ_auto < 0 || arg->XYZ_auto > 1 ) {
		fprintf( stderr, "-autoN must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->dim < 1 || arg->dim > 4 ) {
		fprintf( stderr, "-dim cannot be less than 1 or greater than 4!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->XYZ_auto == 0 && arg->X_final < 1 ) {
		fprintf( stderr, "must provide a value for -xN!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->XYZ_auto == 0 && arg->dim >1 && arg->Y_final < 1 ) {
		fprintf( stderr, "must provide a value for -yN!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->XYZ_auto == 0 && arg->dim >2 && arg->Z_final < 1 ) {
		fprintf( stderr, "must provide a value for -zN!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->XYZ_auto == 0 && arg->dim >3 && arg->T_final < 1 ) {
		fprintf( stderr, "must provide a value for -aN!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->XYZ_auto == 0 && arg->override_bounds < 0 || arg->override_bounds > 1 ) {
		fprintf( stderr, "-over must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->ref < 0 || arg->ref > 1 ) {
		fprintf( stderr, "-ref must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->auto_ref < 0 || arg->auto_ref > 1 ) {
		fprintf( stderr, "-autoRef must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->method < 0 || arg->method > 1 ) {
		fprintf( stderr, "-method must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->def <= 0.0 ) {
		fprintf( stderr, "-def must be a postive value!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->X_correct <= 0.0 ) {
		fprintf( stderr, "-xc must be a postive value!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->Y_correct <= 0.0 ) {
		fprintf( stderr, "-yc must be a postive value!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->Z_correct <= 0.0 ) {
		fprintf( stderr, "-zc must be a postive value!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->T_correct <= 0.0 ) {
		fprintf( stderr, "-tc must be a postive value!\n" ); do_exit = EXIT_ON_HELP;
	}
//	if ( arg->swap_phases < 0 || arg->swap_phases > 1 ) {
//		fprintf( stderr, "-swap must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
//	}
	if ( arg->start_zero < 0 || arg->start_zero > 1 ) {
		fprintf( stderr, "-zero must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->override_incr < 0 || arg->override_incr > 1 ) {
		fprintf( stderr, "-incr must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->mult <= 0.0 || arg->mult > 1.0 ) {
		fprintf( stderr, "-thresh must be more than 0.0 and less than 1.0! (%f)\n", arg->mult ); do_exit = EXIT_ON_HELP;
	}

	if ( arg->mult > 0.0 && arg->mult <= 1.0 ) arg->i_mult = arg->e_mult = arg->mult;

	if ( arg->i_mult <= 0.0 || arg->i_mult > 1.0 ) {
		fprintf( stderr, "-i_mult must be more than 0.0 and less than 1.0! (%f)\n", arg->i_mult ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->e_mult <= 0.0 || arg->e_mult > 1.0 ) {
		fprintf( stderr, "-e_mult must be more than 0.0 and less than 1.0! (%f)\n", arg->e_mult ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->itr == -1.0 ) {
		arg->itr = 10000;
	}
	if ( arg->itr < 0.0 ) {
		fprintf( stderr, "-itr cannot be a negative value except -1 for convergence!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->user < 0 || arg->user > 1 ) {
		fprintf( stderr, "-user must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( arg->mlock < 0 || arg->mlock > 1 ) {
		fprintf( stderr, "-mlock must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	arg->hmsFILE = NONE_hmsFILE_enum;
	if ( !strcmp( arg->fileformat, "phf") ) arg->hmsFILE = PHF;
	if ( !strcmp( arg->fileformat, "dir_phf") ) arg->hmsFILE = DIRECT;
	if ( !strcmp( arg->fileformat, "padded_pipe") ) arg->hmsFILE = PADDED;
	if ( !strcmp( arg->fileformat, "padded_direct") ) arg->hmsFILE = PADDED_DIRECT;
	if ( arg->hmsFILE == NONE_hmsFILE_enum ) {
		fprintf( stderr, "-format must be one of \"phf\", \"dir_phf\", \"padded_pipe\"!\n" );
		do_exit = EXIT_ON_HELP;
	}
	arg->IST = NONE_IST_enum;
	if ( !strcmp( arg->ISTtype, "D") ) arg->IST = D;
	if ( !strcmp( arg->ISTtype, "S") ) arg->IST = S;
	if ( arg->IST == NONE_IST_enum ) {
		fprintf( stderr, "-IST must be either \"D\" or \"S\"!\n" ); do_exit = EXIT_ON_HELP;
	}

	if ( do_exit ) arg_help( arg, stderr, do_exit, NULL );

	return ( 0 );
}

int	arg_scan(arg_t *arg, int argc, char** argv)
{
	int	a = 0;
	int	i = 0;
	
	for( a = 1 ; a < argc ; a++ ) {
		for ( i = 0 ; i < arg->n ; i++ ) {
			if ( !strcmp( argv[a], A[5*i+0] ) ) {
				switch ( A[5*i+1][0] ) {
					case	'i' :	if ( ++a < argc ) { *((int*) arg->p[i]) = (int) atoi( argv[a] ) ;  } break;
					case	'l' :	if ( ++a < argc ) { *((long*) arg->p[i]) =  (long) atoi( argv[a] ) ;  } break;
					case	'f' :	if ( ++a < argc ) { *((float*) arg->p[i]) =  (float) atof( argv[a] ) ;  } break;
					case	'd' :	if ( ++a < argc ) { *((double*) arg->p[i]) =  (double) atof( argv[a] ) ;  } break;
					case	'e' :	if ( ++a < argc ) { *((double*) arg->p[i]) =  (double) atof( argv[a] ) ;  } break;
					case	's' :	if ( ++a < argc ) { strcpy( ((char*) arg->p[i]), argv[a] );  } break;
					case	'x' :	if ( !strcmp( argv[a], "-help" )) arg_help( arg, stderr, EXIT_ON_HELP, argv[0] );
							if ( !strcmp( argv[a], "-develop" )) arg_develop( arg, stderr, EXIT_ON_HELP, argv[0] );
							if ( !strcmp( argv[a], "-info" )) arg_info( arg, stderr, EXIT_ON_INFO );
				}
				break;
			}
		}
		if ( i == arg->n ) {
			fprintf( stderr, "irregular argument %s!\n", argv[a] );
			arg_help( arg, stderr, EXIT_ON_HELP, argv[0] );
		}
	}

	arg_eval( arg );

	if ( strcmp( arg->log_name, "" ) ) arg_log( arg, argc, argv );

	return ( 0 );
}
