#include "util.h"

#include <stdio.h>

#include "args.h"
#include "args_pipe2pipe.h"
#include "readheader_util.h"
#include "readheader_pipe2pipe.h"
#include "readpipe.h"
#include "readphf.h"
#include "sampling.h"
#include "writepipe.h"
#include "writephf.h"

int	main( int argc, char* *argv)
{
	fftw_complex    *fftw_in = NULL;
	fftw_quart      *fftw_2D_in = NULL;
	fftw_oct        *fftw_3D_in = NULL;
	fftw_hex        *fftw_4D_in = NULL;
	fftw_b32        *fftw_5D_in = NULL;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;
	FILE		*res_fp = NULL;
	int		N, N_iter = 0;
	int		N_init = 0;
	int		i, k, n;
	float		fdata[512];

	sampling_t	Sampling;

	arg_t		arg;
	param_t*	Param;

	arg_init( &arg );
	arg_scan( &arg, argc, argv );

	Param = (param_t*) malloc( sizeof( param_t ) );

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

	i = fread( fdata, sizeof( float ), 512, in_fp );

	Param->X_final = arg.X_final; // fprintf(stderr, " Param->X_final : %d\n", Param->X_final);
	Param->Y_final = arg.Y_final; // fprintf(stderr, " Param->Y_final : %d\n", Param->Y_final);
	Param->Z_final = arg.Z_final; // fprintf(stderr, " Param->Z_final : %d\n", Param->Z_final);
	Param->T_final = arg.T_final; // fprintf(stderr, " Param->T_final : %d\n", Param->T_final);
	Param->U_final = arg.U_final; // fprintf(stderr, " Param->U_final : %d\n", Param->U_final);

	Param->twoX_final = 2*arg.X_final;
	Param->twoY_final = 2*arg.Y_final;
	Param->twoZ_final = 2*arg.Z_final;
	Param->twoT_final = 2*arg.T_final;
	Param->twoU_final = 2*arg.U_final;
//  fprintf(stderr, " Param->twoX_final : %ld\n", Param->twoX_final);
//  fprintf(stderr, " Param->twoY_final : %ld\n", Param->twoY_final);
//  fprintf(stderr, " Param->twoZ_final : %ld\n", Param->twoZ_final);
//  fprintf(stderr, " Param->twoT_final : %ld\n", Param->twoT_final);
//  fprintf(stderr, " Param->twoU_final : %ld\n", Param->twoU_final);

	Param->order = arg.order;

	switch ( arg.dim ) {
		case 1: read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 2: read_pipe2pipe_2D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 3: read_pipe2pipe_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 4: read_pipe2pipe_4D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 5: read_pipe2pipe_5D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
	}
// fprintf( stderr, "Param->N_final %ld\n", Param->N_final );

	
	switch ( arg.dim ) {
		case 1: fftw_in  = malloc( Param->N_final * sizeof( fftw_complex ) ); break;
		case 2: fftw_2D_in  = malloc( Param->N_final * sizeof( fftw_quart ) ); break;
		case 3: fftw_3D_in  = malloc( Param->N_final * sizeof( fftw_oct ) ); break;
		case 4: fftw_4D_in  = malloc( Param->N_final * sizeof( fftw_hex ) ); break;
		case 5: fftw_5D_in  = malloc( Param->N_final * sizeof( fftw_b32 ) ); break;
	}
// fprintf( stderr, "fftw_5D_in 0x%p\n", fftw_5D_in );

	Sampling.obtained.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.obtained.n = 0;
        Sampling.missing.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.missing.n = 0;

        Sampling.reject.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.reject.n = 0;
        Sampling.odd_even.v = (int*) malloc( Param->N_final * sizeof( int ) ); Sampling.odd_even.n = 0;

	if ( strcmp( arg.file_name, "" ) ) switch ( arg.dim ) {
                case 1: read_sampling( &Sampling, Param, &arg ); break;
                case 2: read_2D_sampling( &Sampling, Param, &arg ); break;
                case 3: read_3D_sampling( &Sampling, Param, &arg ); break;
                case 4: read_4D_sampling( &Sampling, Param, &arg ); break;
        }


        if ( Sampling.reject.n ) {
                N_init = N_init - Sampling.reject.n;
                Param->fn_end = Param->N_final - N_init;
                if ( Param->fn_end <= 0 ) {
                        fprintf( stderr, "Will not work with a final size smaller that initial; from file: %d, desired: %d!\n", N_init, Param->N_final );
                        exit( 2 );
                }
        }
	for ( N = 0 ; N < N_iter ; N++ ) {

		switch ( arg.dim ) {
			case 1: readPipe( in_fp, (void*) fftw_in, Param, arg ); break;
			case 2: readPipe( in_fp, (void*) fftw_2D_in, Param, arg ); break;
			case 3: readPipe( in_fp, (void*) fftw_3D_in, Param, arg ); break;
			case 4: readPipe( in_fp, (void*) fftw_4D_in, Param, arg ); break;
			case 5: readPipe( in_fp, (void*) fftw_5D_in, Param, arg ); break;
		}		


		switch ( arg.dim ) {
			case 1: writePipe( out_fp, (void*) fftw_in,  Param, arg ); break;
			case 2: writePipe( out_fp, (void*) fftw_2D_in,  Param, arg ); break;
			case 3: writePipe( out_fp, (void*) fftw_3D_in,  Param, arg ); break;
			case 4: writePipe( out_fp, (void*) fftw_4D_in,  Param, arg ); break;
			case 5: writePipe( out_fp, (void*) fftw_5D_in,  Param, arg ); break;
		}

		fflush( NULL );
	
	}
}
