#include "util.h"

#include "args.h"
#include "bruker.h"
#include "args_brr2pipe.h"
#include "readheader.h"
#include "readbrr.h"
#include "sampling.h"
#include "writepipe.h"


int	main( int argc, char* *argv)
{
	fftw_complex	*fftw_in = NULL;
	fftw_quart	*fftw_2D_in = NULL;
	fftw_oct	*fftw_3D_in = NULL;
	fftw_hex	*fftw_4D_in = NULL;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;

	int		N, N_iter = 0;
	int		N_init = 0;
	int		d, i;

	float		fdata[512];

	sampling_t	Sampling;

	bruker_t	*Bruker;
	param_t		*Param;
	arg_t		arg;

	Bruker = (bruker_t*) malloc( sizeof( bruker_t ) );
	Param = (param_t*) malloc( sizeof( param_t ) );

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

	switch ( arg.dim ) {
		case 1: read_brr2pipe_1D_header( fdata, Bruker, Param, out_fp, &arg );
			break;
//		case 2: read_brr2pipe_2D_header( fdata, &N_init, &N_iter, out_fp, &arg );
//			break;
//		case 3: read_brr2pipe_3D_header( fdata, &N_init, &N_iter, out_fp, &arg );
//			break;
//		case 4: read_brr2pipe_4D_header( fdata, &N_init, &N_iter, out_fp, &arg );
//			break;
	}

	Param->twoX_final = 2*Param->X_final;
	Param->twoY_final = 2*Param->Y_final;
	Param->twoZ_final = 2*Param->Z_final;
	Param->twoT_final = 2*Param->T_final;

	switch ( arg.dim ) {
		case 1: Param->N_final = Param->X_final;
			Param->ft_end = 2*Param->N_final;
			break;
//		case 2: Param->N_final = Param->X_final * Param->Y_final;
//			Param->ft_end = 4*Param->N_final;
//			break;
//		case 3: Param->N_final = Param->X_final * Param->Y_final * Param->Z_final;
//			Param->ft_end = 8*Param->N_final;
//			break;
//		case 4: Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final;
//			Param->ft_end = 16*Param->N_final;
//			break;
	}

	switch ( arg.dim ) {
		case 1: fftw_in  = malloc( Bruker->D_final * Param->ft_end * sizeof( fftw_quart ) ); break;
//		case 2: fftw_2D_in  = malloc( Bruker->D_final * Param->ft_end * sizeof( fftw_quart ) ); break;
//		case 3: fftw_3D_in  = malloc( Bruker->D_final * Param->ft_end * sizeof( fftw_oct ) ); break;
//		case 4: fftw_4D_in  = malloc( Bruker->D_final * Param->ft_end * sizeof( fftw_hex ) ); break;
	}

//	Sampling.obtained.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.obtained.n = 0;
//        Sampling.missing.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.missing.n = 0;
//
//        Sampling.reject.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.reject.n = 0;
//        Sampling.odd_even.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.odd_even.n = 0;

//	if ( strcmp( arg.file_name, "" ) ) switch ( arg.dim ) {
//                case 1: read_sampling( &Sampling, Param, &arg ); break;
//                case 2: read_2D_sampling( &Sampling, Param, &arg ); break;
//                case 3: read_3D_sampling( &Sampling, Param, &arg ); break;
//                case 4: read_4D_sampling( &Sampling, Param, &arg ); break;
//       }


//        if ( Sampling.reject.n ) {
//                N_init = N_init - Sampling.reject.n;
//                Param->fn_end = Param->N_final - N_init;
//                if ( Param->fn_end <= 0 ) {
//                        fprintf( stderr, "Will not work with a final size smaller that initial; from file: %d, desired: %d!\n", N_init, Param->N_final );
//                        exit( 2 );
//                }
//        }

	switch ( arg.dim ) {
		case 1: for ( i = 0 ; i < Bruker->D_final * Param->ft_end ; i++ ) setS_1D( fftw_in[i], 0.0 ); break;
//		case 2: for ( i = 0 ; i < Bruker->D_final * Param->ft_end ; i++ ) setS_2D( fftw_2D_in[i], 0.0 ); break;
//		case 3: for ( i = 0 ; i < Bruker->D_final * Param->ft_end ; i++ ) setS_3D( fftw_3D_in[i], 0.0 ); break;
//		case 4: for ( i = 0 ; i < Bruker->D_final * Param->ft_end ; i++ ) setS_4D( fftw_4D_in[i], 0.0 ); break;
	}
			
//	sampling_t *sampling = Sampling.obtained.n == 0 ? NULL : &(Sampling);
	sampling_t *sampling = NULL;

	switch ( arg.dim ) {
		case 1: readBrr( in_fp, (void*) fftw_in, Bruker, Param, arg, sampling ); break;
//		case 2: readBrr( in_fp, (void*) fftw_2D_in, Bruker, Param, arg, sampling ); break;
//		case 3: readBrr( in_fp, (void*) fftw_3D_in, Bruker, Param, arg, sampling ); break;
//		case 4: readBrr( in_fp, (void*) fftw_4D_in, Bruker, Param, arg, sampling ); break;
	}

	for ( d = 0 ; d < Bruker->D_final ; d += 1 ) {

		switch ( arg.dim ) {
			case 1: writePipe( out_fp, (void*) (&fftw_in[d*Param->ft_end]), Param, arg ); break;
//			case 2: writePipe( out_fp, (void*) (&fftw_2D_in[d*Param->ft_end]), Param, arg ); break;
//			case 3: writePipe( out_fp, (void*) (&fftw_3D_in[d*Param->ft_end]), Param, arg ); break;
//			case 4: writePipe( out_fp, (void*) (&fftw_4D_in[d*Param->ft_end]), Param, arg ); break;
		}		

		fflush( NULL );
	
	}

}
