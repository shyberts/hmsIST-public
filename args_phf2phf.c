#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <time.h>

#include "args.h"
#include "args_phf2phf.h"




static	char	*A[] = {"-in",		"s",	"",	"enter data from disk rather than from pipe",\
			"-out",		"s",	"",	"write out data to disk rather than to pipe",\
			"-sched",       "s",    "",     "file name containing sampling schedule; no file name: standard full phf distribution",\

			"-dim",		"i",	"1",	"number of dimensions to be reconstructed", \
			"-xN",		"i",	"0",	"final lenght of x-dim",\
			"-yN",		"i",	"0",	"final length of y-dim",\
\
			"-zN",		"i",	"0",	"final length of z-dim",\
			"-aN",		"i",	"0",	"final length of a-dim",\
                        "-over",        "i",    "0",    "0= ensure all points from sampling file entered ; 1= override safety",\
                        "-ref",         "i",    "0",    "0= first data point in each dimension is 0 ; 1= first data point in each dimension is 1",\

			"-incr",	"i",	"0",	"0= do not override loop count of reconstructions ; 1= do override loop count of reconstructions",\
			"-verb",	"i",	"0",	"verbosoty level",\
			"-user",	"i",	"0",	"0= do not use data in user fileds ; 1= use data in user fields set by FM or IST",\
			"-swap",	"i",	"0",	"0= do not swap phases ; 1= (dim=2) rr,ri,ir,ii -> rr,ir,ri,ii; (dim=3) rrr,rri,rir,... -> rrr,irr,rir,...",\
			"-xproj",	"s",	"",	"layered 2D phase file x & direct dimension",\
			"-yproj",	"s",	"",	"layered 2D phase file y & direct dimension",\
			"-zproj",	"s",	"",	"layered 2D phase file z & direct dimension",\
			"-aproj",	"s",	"",	"layered 2D phase file a & direct dimension",\
			"-log",		"s",	"",	"file name providing log of the run; No file name -> no log",\
\
			"-help",	"x",	"",	"execute help",\
			"-info",	"x",	"",	"shows info" };

int	arg_init(arg_t *arg)
{
	int	i = 0;

	arg_default( arg );

	arg->n = 21;
	arg->p = (void**) malloc( arg->n*sizeof(void*) );

	/* N.B.: the order has to agree with A above! */

	arg->p[i++] = (void*)  (arg->in_name);
	arg->p[i++] = (void*)  (arg->out_name);
	arg->p[i++] = (void*)  (arg->file_name);
	arg->p[i++] = (void*) &(arg->dim);
	arg->p[i++] = (void*) &(arg->X_final);
	arg->p[i++] = (void*) &(arg->Y_final);

	arg->p[i++] = (void*) &(arg->Z_final);
	arg->p[i++] = (void*) &(arg->T_final);
        arg->p[i++] = (void*) &(arg->override_bounds);
        arg->p[i++] = (void*) &(arg->ref);

	arg->p[i++] = (void*) &(arg->override_incr);
	arg->p[i++] = (void*) &(arg->verb);
	arg->p[i++] = (void*) &(arg->user);
	arg->p[i++] = (void*) &(arg->swap_phases);
	arg->p[i++] = (void*)  (arg->xp_name);
	arg->p[i++] = (void*)  (arg->yp_name);
	arg->p[i++] = (void*)  (arg->zp_name);
	arg->p[i++] = (void*)  (arg->tp_name);
	arg->p[i++] = (void*)  (arg->log_name);

	arg->p[i++] = (void*) &(arg->help);
	arg->p[i++] = (void*) &(arg->info);

	if ( i != arg->n ) fprintf(stderr, "SYSTEM error, #args != arg->n\n"), exit( -1 );

	for ( i = 0 ; i < arg->n ; i++ ) {
		switch ( A[4*i+1][0] ) {
			case	'i' :	*((int*) arg->p[i]) = (int) atoi( A[4*i+2] ); break;
			case	'l' :	*((long*) arg->p[i]) =  (long) atoi( A[4*i+2] ); break;
			case	'f' :	*((float*) arg->p[i]) =  (float) atof( A[4*i+2] ); break;
			case	'd' :	*((double*) arg->p[i]) =  (double) atof( A[4*i+2] ); break;
			case	'e' :	*((double*) arg->p[i]) =  (double) atof( A[4*i+2] ); break;
			case	's' :	strcpy( ((char*) arg->p[i]), A[4*i+2] ); break;
			case	'x' :	break;
		}
	}

	return ( 0 );
}

int	arg_help(arg_t *arg, FILE *fp, exit_t do_exit)
{
	int	i = 0;	

	fprintf( fp, "\n%8s [%s]\t(%s)\t%s\n\n", "argument", "def", "curr", "description" ); 
	for ( i = 0 ; i < arg->n ; i++ ) {
		switch ( A[4*i+1][0] ) {
			case	'i' : fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[4*i+0], A[4*i+2],(int) *((int*)arg->p[i]), A[4*i+3] ); break;
			case	'l' : fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[4*i+0], A[4*i+2], (int) *((long*)arg->p[i]), A[4*i+3] ); break;
			case	'f' : fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[4*i+0], A[4*i+2], (float) *((float*)arg->p[i]), A[4*i+3] ); break;
			case	'd' : fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[4*i+0], A[4*i+2], (float) *((double*)arg->p[i]), A[4*i+3] ); break;
			case	'e' : fprintf( fp, "%8s [%s]\t(%e)\t%s\n", A[4*i+0], A[4*i+2], (float) *((double*)arg->p[i]), A[4*i+3] ); break;
			case	's' : fprintf( fp, "%8s [%s]\t(%s)\t%s\n", A[4*i+0], A[4*i+2], (char*)  (arg->p[i]), A[4*i+3] ); break;
			case	'x' : fprintf( fp, "%8s \t\t%s\n", A[4*i+0], A[4*i+3] ); break;
		}
	}

	if ( do_exit ) exit( do_exit );

	return( 0 );
}

int	arg_eval(arg_t *arg)
{
	exit_t	do_exit = NO_EXIT;

	if ( arg->user < 0 || arg->user > 1 ) {
		fprintf( stderr, "-user must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
	if ( !arg->user ) {
		if ( arg->dim < 2 || arg->dim > 4 ) {
			fprintf( stderr, "-dim cannot be less than 2 or greater than 4!\n" ); do_exit = EXIT_ON_HELP;
		}
		if ( arg->X_final < 1 ) {
			fprintf( stderr, "must provide a value for -xN!\n" ); do_exit = EXIT_ON_HELP;
		}
		if ( arg->dim >1 && arg->Y_final < 1 ) {
			fprintf( stderr, "must provide a value for -yN!\n" ); do_exit = EXIT_ON_HELP;
		}
		if ( arg->dim >2 && arg->Z_final < 1 ) {
			fprintf( stderr, "must provide a value for -zN!\n" ); do_exit = EXIT_ON_HELP;
		}
	}
	if ( arg->override_incr < 0 || arg->override_incr > 1 ) {
		fprintf( stderr, "-incr must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}
        if ( arg->override_bounds < 0 || arg->override_bounds > 1 ) {
                fprintf( stderr, "-over must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
        }
        if ( arg->ref < 0 || arg->ref > 1 ) {
                fprintf( stderr, "-ref must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
        }
	if ( arg->swap_phases < 0 || arg->swap_phases > 1 ) {
		fprintf( stderr, "-swap must be either 0 or 1!\n" ); do_exit = EXIT_ON_HELP;
	}

	if ( do_exit ) arg_help( arg, stderr, do_exit );

	return ( 0 );
}

int	arg_log (arg_t *arg, int argc, char** argv)
{
	int	a = 0;
	FILE	*fp;
	time_t	t = time( NULL );
        char    name[1024];

        gethostname( name, 1024 );
	
	if ( (fp = fopen( arg->log_name, "w" ) ) == NULL ) {
		fprintf( stderr, "Cannor write to %s\n", arg->log_name );
		exit( 1 );
	}


	for( a = 0 ; a < argc ; a++ ) fprintf( fp, "%s ", argv[a] ); fprintf( fp , "\n" );

	fprintf( fp, "Running on %s, start time: %s", name, ctime( &t ) );

	arg_info( arg, fp, NO_EXIT ); fprintf( fp , "\n" );
	
	arg_help( arg, fp, NO_EXIT ); fprintf( fp , "\n" );

}

int	arg_scan(arg_t *arg, int argc, char** argv)
{
	int	a = 0;
	int	i = 0;
	
	for( a = 1 ; a < argc ; a++ ) {
		for ( i = 0 ; i < arg->n ; i++ ) {
			if ( !strcmp( argv[a], A[4*i+0] ) ) {
				switch ( A[4*i+1][0] ) {
					case	'i' :	if ( ++a < argc) *((int*) arg->p[i]) = (int) atoi( argv[a] ); break;
					case	'l' :	if ( ++a < argc) *((long*) arg->p[i]) =  (long) atoi( argv[a] ); break;
					case	'f' :	if ( ++a < argc) *((float*) arg->p[i]) =  (float) atof( argv[a] ); break;
					case	'd' :	if ( ++a < argc) *((double*) arg->p[i]) =  (double) atof( argv[a] ); break;
					case	'e' :	if ( ++a < argc) *((double*) arg->p[i]) =  (double) atof( argv[a] ); break;
					case	's' :	if ( ++a < argc) strcpy( ((char*) arg->p[i]), argv[a] ); break;
					case	'x' :	if ( !strcmp( argv[a], "-help" )) arg_help( arg, stderr, EXIT_ON_HELP );
							if ( !strcmp( argv[a], "-info" )) arg_info( arg, stderr, EXIT_ON_INFO );
				}
				break;
			}
		}
		if ( i == arg->n ) {
			fprintf( stderr, "irregular argument %s!\n", argv[a] );
			arg_help( arg, stderr, EXIT_ON_HELP );
		}
	}

	arg_eval( arg );

	if ( strcmp( arg->log_name, "" ) ) arg_log( arg, argc, argv );

	return ( 0 );
}
