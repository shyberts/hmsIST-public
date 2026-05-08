#include "util.h"

#include "args.h"
#include "args_pipe2phf.h"
#include "readheader.h"
#include "readpipe.h"
#include "writephf.h"

int	main( int argc, char* *argv)
{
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

	i = fread( fdata, sizeof( float ), 512, in_fp );

	switch ( arg.dim ) {
		case 2: read_pipe2phf_2D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg ); break;
		case 3: read_pipe2phf_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg ); break;
		case 4: read_pipe2phf_4D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg ); break;
	}

	switch ( arg.dim ) {
		case 2: fftw_2D_in  = malloc( Param->N_final * sizeof( fftw_quart ) ); break;
		case 3: fftw_3D_in  = malloc( Param->N_final * sizeof( fftw_oct ) ); break;
		case 4: fftw_4D_in  = malloc( Param->N_final * sizeof( fftw_hex ) ); break;
	}

Param->no_of_zero = 0;
	for ( N = 0 ; N < 2*N_iter ; N++ ) {

		switch ( arg.dim ) {
			case 2: readPipe( in_fp, (void*) fftw_2D_in, Param, arg ); break;
			case 3: readPipe( in_fp, (void*) fftw_3D_in, Param, arg ); break;
			case 4: readPipe( in_fp, (void*) fftw_4D_in, Param, arg ); break;
		}		

		switch ( arg.dim ) {
			case 2: writePhf( out_fp, (void*) fftw_2D_in, Param, arg, 2, NULL ); break;
			case 3: writePhf( out_fp, (void*) fftw_3D_in, Param, arg, 2, NULL ); break;
			case 4: writePhf( out_fp, (void*) fftw_4D_in, Param, arg, 2, NULL ); break;
		}

		fflush( NULL );
	
	}
fprintf( stderr,"No of zeros = %ld\n", Param->no_of_zero);
}

