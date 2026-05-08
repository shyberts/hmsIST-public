#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <time.h>

#include "args.h"

#include "copywright.h"

#define	XINCLUDE(x) #x
#define INCLUDE(x) XINCLUDE(x)

#define	XVERS(x) #x
#define VERS(x) XVERS(x)

#define	XDATE(x) #x
#define DATE(x) XDATE(x)

#define	XTIME(x) #x
#define TIME(x) XTIME(x)

#ifndef DYNAMIC_LIB
#error "DYNAMIC_LIB is not defined!"
#endif
#if DYNAMIC_LIB == args_ist 
#include "args_ist.h"
#endif
#if DYNAMIC_LIB == args_pipe2phf 
#include "args_pipe2phf.h"
#endif
#if DYNAMIC_LIB == args_pipe2pipe 
#include "args_pipe2pipe.h"
#endif
#if DYNAMIC_LIB == args_phf2pipe
#include "args_phf2pipe.h"
#endif
#if DYNAMIC_LIB == args_phf2phf
#include "args_phf2phf.h"
#endif
#if DYNAMIC_LIB == args_deconv
#include "args_deconv.h"
#endif
#if DYNAMIC_LIB == args_hmsShape 
#include "args_hmsShape.h"
#endif
#if DYNAMIC_LIB == args_phfReduce 
#include "args_phfReduce.h"
#endif	
#if DYNAMIC_LIB == args_PGSselect
#include "args_PGSselect.h"
#endif

void	arg_default(arg_t *arg)
{
	strcpy(arg->in_name, "" );
	strcpy(arg->out_name, "" );
	strcpy(arg->file_name, "" );
	arg->IST = NONE_IST_enum;
	arg->hmsFILE = NONE_hmsFILE_enum;
	arg->dim = 0;
	arg->X_final = 0;

	arg->Y_final = 0;
	arg->Z_final = 0;
	arg->T_final = 0;
	arg->XYZ_auto = 0;
	arg->override_bounds = 0;
	arg->ref = 0;
	arg->auto_ref = 0;

	arg->fft_partial = 0;
	arg->fixX = NO_FIX;
	arg->fixY = NO_FIX;
	arg->fixZ = NO_FIX;
	arg->fixT = NO_FIX;

	arg->method = 0;
	arg->def = 1.0;;
	arg->X_correct = 1.0;
	arg->Y_correct = 1.0;
	arg->Z_correct = 1.0;
	arg->T_correct = 1.0;
	arg->X_p0 = 0.0;
	arg->Y_p0 = 0.0;
	arg->Z_p0 = 0.0;
	arg->T_p0 = 0.0;
	arg->X_p1 = 0.0;
	arg->Y_p1 = 0.0;
	arg->Z_p1 = 0.0;
	arg->T_p1 = 0.0;

	strcpy(arg->xp_name, "" );
	strcpy(arg->yp_name, "" );
	strcpy(arg->zp_name, "" );
	strcpy(arg->tp_name, "" );

	arg->NUA = 0;
	arg->swap_phases = 0;
	arg->alt_neg = 0 ;
	arg->ve = 0;

	arg->start_zero = 1;
	arg->override_incr = 0;
	arg->i_mult = 0.9;
	arg->e_mult = 0.9;
	arg->itr = 5;
	arg->xExt = 0;
	arg->yExt = 0;
	arg->zExt = 0;
	arg->tExt = 0;

	strcpy(arg->sampling, "" );
	arg->worst = 0;
	arg->PGS1only = 0;
	arg->PGS2only = 0;

	arg->order = 1;

	arg->debug = 0;
	arg->verb = 0;
	arg->mult = 0.9;
	arg->mult_default = 0.9;
	arg->user = 1;
	strcpy(arg->residual_name, "" );
	arg->mlock = 0;
	strcpy(arg->log_name, "" );
	arg->help = 0;

	arg->info = 0;
}

int	arg_info( arg_t *arg, FILE *fp, exit_t do_exit )
{

	char 	compile_vers[120] = "";
	char 	compile_date[120] = "";
	char 	compile_time[120] = "";

	strcpy( compile_vers, VERS(COMPILE_VERS) );
	strcpy( compile_date, DATE(COMPILE_DATE) );
	strcpy( compile_time, TIME(COMPILE_TIME) );

	fprintf( fp, INFO1 ); fprintf( fp, "\n\n" );
	fprintf( fp, "Version: %s Compiled: %s %s\n\n", compile_vers , compile_date , compile_time );
	fprintf( fp, INFO2 ); fprintf( fp, "\n\n" );
	fprintf( fp, INFO3 ); fprintf( fp, "\n\n" );
	fprintf( fp, INFO4 ); fprintf( fp, "\n\n" );
	fprintf( fp, INFO5 ); fprintf( fp, "\n\n" );
	fprintf( fp, INFO6 ); fprintf( fp, "\n\n" );

	if ( do_exit ) exit( do_exit );

	return( 0 );
}




void	arg_log (arg_t *arg, int argc, char** argv)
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
	
	arg_help( arg, fp, NO_EXIT, NULL ); fprintf( fp , "\n" );

}
