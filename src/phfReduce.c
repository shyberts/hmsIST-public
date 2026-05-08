#include "util.h"

#include <signal.h>
#include <stdio.h>

#include "args.h"
#include "args_phfReduce.h"
#include "readheader.h"
#include "readphf.h"
#include "sampling.h"
#include "writephf.h"
#include "fft_util.h"

typedef void (*sighandler_t)(int);


int	main( int argc, char** argv)
{
	float		fdata[512];
	fftw_complex	 *fftw_in;
	fftw_quart	 *fftw_2D_in;
	fftw_oct	 *fftw_3D_in;
	fftw_hex	 *fftw_4D_in;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;

	double		thresh = 0;

	param_t		*Param;
	arg_t		arg;

	sampling_t	Sampling;

	int		i, N, N_iter = 0;
	int		N_init = 0;



	Param = (param_t*) malloc( sizeof( param_t ) );

	/* configure arg and Param */ {

		arg_init( &arg );

		arg_scan( &arg, argc, argv );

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

		Param->X_final = arg.X_final;
		Param->Y_final = arg.Y_final;
		Param->Z_final = arg.Z_final;
		Param->T_final = arg.T_final;
		Param->twoX_final = 2*arg.X_final;
		Param->twoY_final = 2*arg.Y_final;
		Param->twoZ_final = 2*arg.Z_final;
		Param->twoT_final = 2*arg.T_final;

		switch ( arg.dim ) {
			case 1:
				Param->N_final = Param->X_final;
				Param->ft_end = 2*Param->N_final;
				break;
			case 2: 
				Param->N_final = Param->X_final * Param->Y_final;
				Param->ft_end = 4*Param->N_final;
				break;
			case 3: 
				Param->N_final = Param->X_final * Param->Y_final * Param->Z_final;
				Param->ft_end = 8*Param->N_final;
				break;
			case 4: 
				Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final;
				Param->ft_end = 16*Param->N_final;
				break;
		}

	}

//	Param->fn_end = Param->N_final - N_init;

//	if ( Param->fn_end <= 0 && !arg.override_bounds ) {
//		fprintf( stderr, "Will not work with a final size smaller that initial; from file: %d, desired: %d!\n", N_init, Param->N_final ); exit( 2 );
//	}


	Param->coord_choice = 2;

	Sampling.obtained.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.obtained.n = 0;
	Sampling.missing.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.missing.n = 0;

	Sampling.reject.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.reject.n = 0;
	Sampling.odd_even.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.odd_even.n = 0;

	switch ( arg.dim ) {
		case 1: read_sampling( &Sampling, Param, &arg ); break;
		case 2: read_2D_sampling( &Sampling, Param, &arg ); break;
		case 3: read_3D_sampling( &Sampling, Param, &arg ); break;
		case 4: read_4D_sampling( &Sampling, Param, &arg ); break;
	}


	i = fread( fdata, sizeof( float ), 512, in_fp );

	switch ( arg.dim ) {
		case 1: read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, NULL, Param, &arg, &Sampling ); break;
		case 2:	read_phf2phf_2D_header( fdata, &N_init, &N_iter, out_fp, NULL, Param, &arg, &Sampling ); break;
		case 3: read_phf2phf_3D_header( fdata, &N_init, &N_iter, out_fp, NULL, Param, &arg, &Sampling ); break;
		case 4: read_phf2phf_4D_header( fdata, &N_init, &N_iter, out_fp, NULL, Param, &arg, &Sampling ); break;
	}


	if ( Sampling.reject.n ) { 
		N_init = N_init - Sampling.reject.n;
		Param->fn_end = Param->N_final - N_init;
		if ( Param->fn_end <= 0 ) {
			fprintf( stderr, "Will not work with a final size smaller that initial; from file: %d, desired: %d!\n", N_init, Param->N_final );
			exit( 2 );
		}
	}

	switch ( arg.dim ) {

		int	i;

		case 1:
			fftw_in = malloc( Param->ft_end * sizeof( fftw_complex ) );

			for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_in[i], 0.0 );

			break;
			
		case 2: 
			fftw_2D_in  = malloc( Param->ft_end * sizeof( fftw_quart ) );

			for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_in[i], 0.0 );

			break;
		case 3: 
			fftw_3D_in  = malloc( Param->ft_end * sizeof( fftw_oct ) );

			for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_in[i], 0.0 );

			break;
		case 4: 
			fftw_4D_in  = malloc( Param->ft_end * sizeof( fftw_hex ) );

			for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_in[i], 0.0 );

			break;
	}
			
	if ( arg.override_incr ) N_iter = arg.override_incr;

	for ( N = 0 ; N < N_iter ; N++ ) {

		switch ( arg.dim ) {
			case 1:
				readPhf( in_fp , fftw_in, &N_init, Param, arg, 2, NULL ); break;
			case 2: 
				readPhf( in_fp , fftw_2D_in, &N_init, Param, arg, 2, NULL ); break;
			case 3: 
				readPhf( in_fp , fftw_3D_in, &N_init, Param, arg, 2, NULL ); break;
			case 4:
				readPhf( in_fp , fftw_4D_in, &N_init, Param, arg, 2, NULL ); break;
		}


		switch ( arg.dim ) {
			case 1:	
				writePhf( out_fp , fftw_in, Param, arg, 2, &Sampling );  break;
			case 2:	
				writePhf( out_fp , fftw_2D_in, Param, arg, 2, &Sampling );  break;
			case 3: 
                                writePhf( out_fp , fftw_3D_in, Param, arg, 2, &Sampling ); break;
			case 4: 
                                writePhf( out_fp , fftw_4D_in, Param, arg, 2, &Sampling ); break;
		}

		fflush( NULL );
	
	}

}
