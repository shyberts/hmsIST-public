#include "util.h"

#include "args.h"
#include "args_pipe2pipe.h"
#include "readheader_util.h"
#include "readheader_pipe2pipe.h"
#include "readpipe.h"
#include "readphf.h"
#include "writepipe.h"
#include "writephf.h"

int	main( int argc, char* *argv)
{
	fftw_complex    *fftw_in = NULL;
	fftw_quart      *fftw_2D_in = NULL;
	fftw_oct        *fftw_3D_in = NULL;
	fftw_hex        *fftw_4D_in = NULL;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;
	FILE		*res_fp = NULL;
	int		N, N_iter = 0;
	int		N_init = 0;
	int		i, k, n;
	float		fdata[512];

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

	fread( fdata, sizeof( float ), 512, in_fp );

	switch ( arg.dim ) {
		case 1: read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 2: read_pipe2pipe_2D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 3: read_pipe2pipe_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 4: read_pipe2pipe_4D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
//	    5 | void read_pipe2pipe_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling );

	}

	switch ( arg.dim ) {
		case 1: fftw_in  = malloc( Param->ft_end * sizeof( fftw_complex ) ); break;
		case 2: fftw_2D_in  = malloc( Param->ft_end * sizeof( fftw_quart ) ); break;
		case 3: fftw_3D_in  = malloc( Param->ft_end * sizeof( fftw_oct ) ); break;
		case 4: fftw_4D_in  = malloc( Param->ft_end * sizeof( fftw_hex ) ); break;
	}

	for ( N = 0 ; N < N_iter ; N++ ) {

		switch ( arg.dim ) {
			case 1: readPipe( in_fp, (void*) fftw_in, Param, arg ); break;
			case 2: readPipe( in_fp, (void*) fftw_2D_in, Param, arg ); break;
			case 3: readPipe( in_fp, (void*) fftw_3D_in, Param, arg ); break;
			case 4: readPipe( in_fp, (void*) fftw_4D_in, Param, arg ); break;
		}		

		switch ( arg.dim ) {
			case 1: writePipe( out_fp, (void*) fftw_in,  Param, arg ); break;
			case 2: writePipe( out_fp, (void*) fftw_2D_in,  Param, arg ); break;
			case 3: writePipe( out_fp, (void*) fftw_3D_in,  Param, arg ); break;
			case 4: writePipe( out_fp, (void*) fftw_4D_in,  Param, arg ); break;
		}

		fflush( NULL );
	
	}
}
