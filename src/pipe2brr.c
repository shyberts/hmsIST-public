#include "util.h"

#include "args.h"
#include "bruker.h"
#include "args_pipe2brr.h"
#include "readheader.h"
#include "readpipe.h"
#include "writebrr.h"

int	main( int argc, char* *argv)
{
	fftw_complex	*fftw_in = NULL;
	fftw_quart      *fftw_2D_in = NULL;
	fftw_oct        *fftw_3D_in = NULL;
	fftw_hex        *fftw_4D_in = NULL;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;
	int		N, N_iter = 0;
	int		N_init = 0;
	int		d, i, k, n;
	float		fdata[512];

	arg_t		arg;
	param_t*	Param;
	bruker_t*	Bruker;

	arg_init( &arg );
	arg_scan( &arg, argc, argv );

	Param = (param_t*) malloc( sizeof( param_t ) );
	Bruker = (bruker_t*) malloc( sizeof( bruker_t ) );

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
		case 1: read_pipe2brr_1D_header( fdata, Bruker, Param, out_fp, &arg ); break;
//		case 2: read_pipe2phf_2D_header( fdata, &N_init, &N_iter, out_fp, Param, &arg ); break;
//		case 3: read_pipe2phf_3D_header( fdata, &N_init, &N_iter, out_fp, Param, &arg ); break;
//		case 4: read_pipe2phf_4D_header( fdata, &N_init, &N_iter, out_fp, Param, &arg ); break;
	}

	Param->twoX_final = 2*Param->X_final;
	Param->twoY_final = 2*Param->Y_final;
	Param->twoZ_final = 2*Param->Z_final;
	Param->twoT_final = 2*Param->T_final;

        switch ( arg.dim ) {
                case 1: Param->N_final = Param->X_final;
                        Param->ft_end = 2*Param->N_final;
                        break;
//              case 2: Param->N_final = Param->X_final * Param->Y_final;
//                      Param->ft_end = 4*Param->N_final;
//                      break;
//              case 3: Param->N_final = Param->X_final * Param->Y_final * Param->Z_final;
//                      Param->ft_end = 8*Param->N_final;
//                      break;
//              case 4: Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final;
//                      Param->ft_end = 16*Param->N_final;
//              break;
	}

	switch ( arg.dim ) {
		case 1: fftw_in  = malloc( Bruker->D_final * Param->ft_end * sizeof( fftw_complex ) ); break;
//		case 2: fftw_2D_in  = malloc( Param->ft_end * sizeof( fftw_quart ) ); break;
//		case 3: fftw_3D_in  = malloc( Param->ft_end * sizeof( fftw_oct ) ); break;
//		case 4: fftw_4D_in  = malloc( Param->ft_end * sizeof( fftw_hex ) ); break;
	}

	for ( d = 0 ; d < Bruker->D_final ; d += 1 ) {

		switch ( arg.dim ) {
			case 1: readPipe( in_fp, (void*) (&fftw_in[d*Param->ft_end]), Param, arg ); break;
//			case 2: readPipe( in_fp, (void*) fftw_2D_in, Param, arg ); break;
//			case 3: readPipe( in_fp, (void*) fftw_3D_in, Param, arg ); break;
//			case 4: readPipe( in_fp, (void*) fftw_4D_in, Param, arg ); break;
		}		
	}

	switch ( arg.dim ) {
		case 1: writeBrr( out_fp, (void*) fftw_in, Bruker, Param, arg, NULL ); break;
//		case 2: writePhf( out_fp, (void*) fftw_2D_in, Param, arg, NULL ); break;
//		case 3: writePhf( out_fp, (void*) fftw_3D_in, Param, arg, NULL ); break;
//		case 4: writePhf( out_fp, (void*) fftw_4D_in, Param, arg, NULL ); break;
	}

	fflush( NULL );
	
}
