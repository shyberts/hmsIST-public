#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <time.h>

#include "args.h"
#include "args_PGSselect.h"

#include "copywright.h"

static	char	*A[] = {"-dim",		"i",	"1",	"v",	"number of dimension",\
	
			"-out",		"s",	"",	"v",	"write out data to disk rather than to pipe",\

\
			"-sampling",	"s",	"",	"v",	"sampling",\
			"-worst",	"i",	"0",	"v",	"-worst 1: use worst only, best default",\
			"-PGS1",	"i",	"0",	"v",	"-PGS1 1: use PGS1 only",\
			"-PGS2",	"i",	"0",	"v",	"-PGS2 1: use PGS2 only",\
			"-list",	"i",	"0",	"v",	"-list 1: print a list",\
\
			"-verb",	"i",	"0",	"v",	"verbosoty level",\

			"-log",		"s",	"",	"v",	"file name providing log of the run; N.B. no file name indicate no log",\

			"-help",	"x",	"",	"v",	"execute help",\

			"-info",	"x",	"",	"v",	"shows info" };


int	arg_init(arg_t *arg)
{
	int	i = 0;

	arg_default( arg );

	arg->n = 11;
	arg->p = (void**) malloc( arg->n*sizeof(void*) );

	/* N.B.: the order has to agree with A above! */

	arg->p[i++] = (void*) &(arg->dim);
	arg->p[i++] = (void*)  (arg->out_name);

	arg->p[i++] = (void*)  (arg->sampling);
	arg->p[i++] = (void*) &(arg->worst);
	arg->p[i++] = (void*) &(arg->PGS1only);
	arg->p[i++] = (void*) &(arg->PGS2only);
	arg->p[i++] = (void*) &(arg->list);

	arg->p[i++] = (void*) &(arg->verb);
	arg->p[i++] = (void*)  (arg->log_name);
//	arg->p[i++] = (void*)  (arg->residual_name);
	arg->p[i++] = (void*) &(arg->help);

	arg->p[i++] = (void*) &(arg->info);

	if ( i != arg->n ) fprintf(stderr, "SYSTEM error, #args != arg->n\n"), exit( -1 );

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
			case	'i' : if ( A[5*i+3][0] == 'n' ) fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[5*i+0], A[5*i+2],(int) *((int*)arg->p[i]), A[5*i+4] ); break;
			case	'l' : if ( A[5*i+3][0] == 'n' ) fprintf( fp, "%8s [%s]\t(%i)\t%s\n", A[5*i+0], A[5*i+2], (int) *((long*)arg->p[i]), A[5*i+4] ); break;
			case	'f' : if ( A[5*i+3][0] == 'n' ) fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[5*i+0], A[5*i+2], (float) *((float*)arg->p[i]), A[5*i+4] ); break;
			case	'd' : if ( A[5*i+3][0] == 'n' ) fprintf( fp, "%8s [%s]\t(%3.1f)\t%s\n", A[5*i+0], A[5*i+2], (float) *((double*)arg->p[i]), A[5*i+4] ); break;
			case	'e' : if ( A[5*i+3][0] == 'n' ) fprintf( fp, "%8s [%s]\t(%e)\t%s\n", A[5*i+0], A[5*i+2], (float) *((double*)arg->p[i]), A[5*i+4] ); break;
			case	's' : if ( A[5*i+3][0] == 'n' ) fprintf( fp, "%8s [%s]\t(%s)\t%s\n", A[5*i+0], A[5*i+2], (char*)  (arg->p[i]), A[5*i+4] ); break;
			case	'x' : if ( A[5*i+3][0] == 'n' ) fprintf( fp, "%8s \t\t%s\n", A[5*i+0], A[5*i+4] ); break;
		}
	}

	if ( do_exit ) exit( do_exit );

	return( 0 );
}

int	arg_eval(arg_t *arg)
{
	exit_t	do_exit = NO_EXIT;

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
