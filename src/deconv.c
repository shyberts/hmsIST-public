#include "util.h"

#include <signal.h>

#include "args.h"
#include "args_ist.h"
#include "fft.h"
#include "fft_full.h"
#include "istLoop.h"
#include "readheader.h"
#include "readphf.h"
#include "readpipe.h"
#include "sampling.h"
#include "writephf.h"
#include "readpipe.h"
#include "writepipe.h"
#include "read_directpipe.h"
#include "readphfDirect.h"
#include "istLoop.h"
// #include "bruker.h"

#define TRUE 1
#define FALSE 0

#define	TRUE 1
#define FALSE 0

FILE	*l2r_fp = NULL;
void	*fftw_mats[5] = { NULL, NULL, NULL, NULL, NULL };

typedef void (*sighandler_t)(int);

// void sigproc(void);
// void quitproc(void);
// void stopproc(FILE *out_fp, void* data_out, param_t* Param, arg_t arg, sampling_t* Sampling));


int	main( int argc, char** argv)
{
	fftw_complex	 *fftw_in, *fftw_fft, *fftw_tmp, *fftw_res, *fftw_tmp2;
	double		 *fftd_1d_mod;
	float		 *fftd_1d_profile = NULL;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;
	FILE		*res_fp = NULL;
	FILE		*prof_fp = NULL;

	double		thresh = 0;
	float		fdata[512];
	float		pdata[512];

	param_t		*Param = NULL;
	arg_t		arg;

	sampling_t	Sampling;
	ivect_t		All;
	super_t		s;

	int		i, N, N_iter = 0;
	int		N_init = 0;
	int		dummy_i = 0;


	Param = (param_t*) malloc( sizeof( param_t ) );

	Param->d = NULL;
	Param->deconv = (deconv_t*) malloc( sizeof( deconv_t ) );
	Param->Xheader = (header_t*) malloc( sizeof( header_t ) );

	/* configure arg and Param */ {

		fprintf( stderr, "NEW\n");

		arg_init( &arg );

		arg_scan( &arg, argc, argv );

		if ( strcmp( arg.prof_name, "" ) ) {
			if ( (prof_fp = fopen( arg.prof_name, "r")) == NULL ) {
				fprintf( stderr, "Cannot find file %s!\n", arg.prof_name );
				exit( 1 );
			}
		}
//		fprintf( stderr, "prof_fp = %x, arg.prof_name = %s\n", (unsigned int)prof_fp, arg.prof_name );

		if ( strcmp( arg.in_name, "" ) ) {
			if ( (in_fp = fopen( arg.in_name, "r")) == NULL ) {
				fprintf( stderr, "Cannot find file %s!\n", arg.in_name );
				exit( 1 );
			}
		}

		if ( strcmp( arg.out_name, "" ) ) {
			if ( (out_fp = fopen( arg.out_name, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", arg.out_name );
				exit( 1 );
			}
		}

		if ( strcmp( arg.residual_name, "") ) {
			if ( (res_fp = fopen( arg.residual_name, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "residual.fid" );
				exit( 1 );
			}
		}


	}

	arg.debug = 0;
	arg.dim = 1;
	arg.intZF = 1;

	fprintf( stderr, "1\n");

	dummy_i = fread( fdata, sizeof( float ), 512, in_fp );
	if ( prof_fp ) dummy_i = fread( pdata, sizeof( float ), 512, prof_fp );
 
	arg.X_final = fdata[FDSIZE];

	switch ( arg.dim ) {
		case 1:	{
			int	mult_zf = 1;
			int	i;

			read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL );

			N_init = fdata[FDSIZE];

			for ( i = 0 ; i < arg.intZF ; i++ ) mult_zf *= 2;
			
			Param->X_final = N_init;
			Param->twoX_final = mult_zf*N_init;


fprintf( stderr, "SW = %f\n", (float) (Param->Xheader)->sw );
			if (arg.deconvSw != 0.0 ) {
				(Param->Xheader)->sw = arg.deconvSw;
			} else {
        	     		(Param->Xheader)->sw = fdata[swstate( fdata, 1 )];
			}
fprintf( stderr, "SW = %f\n", (float) (Param->Xheader)->sw );
			(Param->deconv)->dw = arg.deconvDw;
			(Param->deconv)->J = arg.deconvJ;
			(Param->deconv)->lvl = arg.deconvLvl;
			Param->ve = arg.ve;
			Param->method = arg.method;

			Param->N_final = Param->X_final;
			Param->ft_end = Param->twoX_final;
		}
	}


	fprintf( stderr, "2\n");

	Sampling.obtained.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.obtained.n = 0;
	Sampling.missing.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.missing.n = 0;

	Sampling.reject.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.reject.n = 0;
	Sampling.odd_even.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.odd_even.n = 0;
	All.v = (int*) malloc( Param->N_final * sizeof( int ) ); All.n = 0;

	fprintf( stderr, "3\n");

	switch ( arg.dim ) {

		int	i;

		case 1:
			fftw_in  = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
			fftw_fft = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
			fftw_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
			fftw_res = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
			fftw_tmp2= fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
			fftd_1d_mod = (double*) malloc( Param->ft_end * sizeof( double ) );
			if ( prof_fp ) fftd_1d_profile = (float*) malloc( Param->ft_end * sizeof( float ) );
			for ( i = 0 ; i < Param->ft_end ; i++ ) fftd_1d_mod[i] = 1.0;
			if ( prof_fp ) for ( i = 0 ; i < Param->ft_end ; i++ ) fftd_1d_profile[i] = 0.0;
			break;
	}
//	fprintf( stderr, "4, prof_fp = %x, fftd_1d_profile = %x\n", (unsigned int)prof_fp, (unsigned int)fftd_1d_profile );
	fprintf( stderr, "Param->ft_end = %d ; Param->X_final = %d\n", (int)Param->ft_end, (int)Param->X_final );
	if ( fftd_1d_profile ) readreal( prof_fp, fftd_1d_profile, Param->X_final );			
	fprintf( stderr, "4.5\n");

	set_fftw_1D_mod( fftd_1d_mod, fftd_1d_profile, Param, &Sampling );

	fprintf( stderr, "Param->ft_end = %d ; Param->X_final = %d\n", (int)Param->ft_end, (int)Param->X_final );
	for ( i = 0 ; i < Param->ft_end ; i++ ) fprintf( stderr, "fftd_1d_mod[%i], %f\n", i, (float)fftd_1d_mod[i]  );
	fprintf( stderr, "5\n");

	if ( arg.override_incr ) N_iter = arg.override_incr;
	for ( N = 0 ; N < N_iter ; N++ ) {
	fprintf( stderr, "%d/%d\n", N, N_iter);

		int	i;
		int	n;
		int	nr = 0;
		int	iteration = 0;
		double	sum_r = 0.0; 
		double	sum_i = 0.0; 

		switch ( arg.dim ) {
			case 1: 
				for ( i = 0 ; i < Param->ft_end ; i++ ) {
					setS_1D( fftw_in[i], 0.0 ); setS_1D( fftw_res[i], 0.0 );
					setS_1D( fftw_fft[i], 0.0 ); setS_1D( fftw_tmp[i], 0.0 );
				}
				readPhf( in_fp , fftw_in, &N_init, Param, arg, 2,NULL ); break;
		}


		switch ( arg.dim ) {
			case 1:	{
				fftw_1D_modify( fftw_in, fftd_1d_mod, FFTW_FORWARD, Param );
				fftw_1D( fftw_in, fftw_res, FFTW_FORWARD, Param, s );
				thresh = find_threshold_1D( fftw_res, Param ); thresh *= arg.i_mult;
				threshold_1D( fftw_res, fftw_fft, thresh, Param );
			} break;
		}
		
		switch ( arg.dim ) {
			case 1: {
if (arg.debug) fprintf( stderr, "case %d\n", 1 );
				 fftw_mats[0] = fftw_in;
				 fftw_mats[1] = fftw_fft;
				 fftw_mats[2] = fftw_tmp;
				 fftw_mats[3] = fftw_res;
				 fftw_mats[4] = fftw_tmp2;
			} break;
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[0] ) = %lf\n",  residual_1D( fftw_mats[0], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[1] ) = %lf\n",  residual_1D( fftw_mats[1], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[2] ) = %lf\n",  residual_1D( fftw_mats[2], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[3] ) = %lf\n",  residual_1D( fftw_mats[3], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[4] ) = %lf\n",  residual_1D( fftw_mats[4], Param ) );
		}

		arg.IST = D;
if (arg.debug) fprintf( stderr, "entering istLoop\n" );
		istLoop( fftw_mats, Sampling, &All, l2r_fp, N, N_iter, N_init, arg, Param );
if (arg.debug) fprintf( stderr, "exiting istLoop\n" );

if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[0] ) = %lf\n",  residual_1D( fftw_mats[0], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[1] ) = %lf\n",  residual_1D( fftw_mats[1], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[2] ) = %lf\n",  residual_1D( fftw_mats[2], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[3] ) = %lf\n",  residual_1D( fftw_mats[3], Param ) );
if (arg.debug) fprintf ( stderr, " :: V( fftw_mats[4] ) = %lf\n",  residual_1D( fftw_mats[4], Param ) );
		switch ( arg.dim ) {
			case 1: {
if (arg.debug) fprintf( stderr, "case %d\n", 1 );
				 fftw_in = fftw_mats[0];
				 fftw_fft = fftw_mats[1];
				 fftw_tmp = fftw_mats[2];
				 fftw_res = fftw_mats[3];
				 fftw_tmp2 = fftw_mats[4];
//				writePipe( out_fp , fftw_tmp, Param, arg ); 
				if ( res_fp ) writePipe( res_fp , fftw_in, Param, arg );
			} break;
		}

		switch ( arg.dim ) {
			case 1: {
				double mult = Param->N_final / (N_init-Sampling.missing.n);
				fftw_1D( fftw_fft, fftw_tmp, FFTW_BACKWARD, Param, s );
				reset_1D( fftw_tmp, All, mult, TRUE, Param );
			} break;
		}


		switch ( arg.dim ) {
			case 1: {
				writePipe( out_fp , fftw_tmp, Param, arg ); 
				if ( res_fp ) writePipe( res_fp , fftw_in, Param, arg );
			} break;
		}

		if ( arg.verb ) fprintf( stderr, "done %d iterations\n", iteration );

		fflush( NULL );
	
	}

}
