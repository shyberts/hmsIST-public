#include "util.h"

#include <signal.h>

#include "args.h"
#include "args_ist.h"
#include "fft.h"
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
// #include "bruker.h"

#define TRUE 1
#define FALSE 0

int	main( int argc, char** argv)
{
	fftw_complex	*fftw_in = NULL, *fftw_fft = NULL, *fftw_tmp = NULL, *fftw_res = NULL, *fftw_tmp2 = NULL;
	fftw_quart	*fftw_2D_in = NULL, *fftw_2D_fft = NULL, *fftw_2D_tmp = NULL, *fftw_2D_res = NULL, *fftw_2D_tmp2 = NULL;
	fftw_oct	*fftw_3D_in = NULL, *fftw_3D_fft = NULL, *fftw_3D_tmp = NULL, *fftw_3D_res = NULL, *fftw_3D_tmp2 = NULL;
	fftw_hex	*fftw_4D_in = NULL, *fftw_4D_fft = NULL, *fftw_4D_tmp = NULL, *fftw_4D_res = NULL, *fftw_4D_tmp2 = NULL;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;
	FILE		*res_fp = NULL;
	FILE		*l2r_fp = NULL;
	FILE		*tst_fp = NULL;

	double		thresh = 0;
	float		fdata[512];

	param_t		*Param;
	arg_t		arg;

	sampling_t	Sampling;
	ivect_t		All;

	int		N, N_iter = 0;
	int		N_init = 0;
	int		i = 0;
	int		dummy_i = 0;

	void		*fftw_mats[5] = { NULL, NULL, NULL, NULL, NULL };





//        signal(SIGINT, (sighandler_t) sigproc);
//        signal(SIGQUIT, (sighandler_t) quitproc);

//	if ( !fftw_init_threads() ) exit( 9 );

//	fftw_plan_with_nthreads( 8 );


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

		if ( strcmp( arg.residual_name, "") ) {
			if ( (res_fp = fopen( arg.residual_name, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", arg.residual_name );
				exit( 1 );
			}
		}
			if ( (res_fp = fopen( "dump", "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", arg.residual_name );
				exit( 1 );
			}

		if ( strcmp( arg.l2_residual_name, "") ) {
			if ( (l2r_fp = fopen( arg.l2_residual_name, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", arg.l2_residual_name );
				exit( 1 );
			}
		}

		if ( arg.XYZ_auto ) {
			switch ( arg.dim ) {
			case 1: setAuto_sampling( &arg ); break;
			case 2: setAuto_2D_sampling( &arg ); break;
			case 3: setAuto_3D_sampling( &arg ); break;
			case 4: setAuto_4D_sampling( &arg ); break;
			}
		}

		Param->X_init = 0;
		Param->Y_init = 0;
		Param->Z_init = 0;
		Param->T_init = 0;
		Param->U_init = 0;

		Param->X_final = arg.X_final;
		Param->Y_final = arg.Y_final;
		Param->Z_final = arg.Z_final;
		Param->T_final = arg.T_final;
		Param->U_final = arg.U_final;
		Param->twoX_final = arg.X_final;
		Param->twoY_final = arg.Y_final;
		Param->twoZ_final = arg.Z_final;
		Param->twoT_final = arg.T_final;
		Param->twoU_final = arg.U_final;
		for ( i = 1 ; i <= arg.intZF ; i++ ) {
			Param->twoX_final *= 2;
			Param->twoY_final *= 2;
			Param->twoZ_final *= 2;
			Param->twoT_final *= 2;
			Param->twoU_final *= 2;
		}
		Param->xExt = arg.xExt;
		Param->yExt = arg.yExt;
		Param->zExt = arg.tExt;
		Param->tExt = arg.tExt;

		Param->method = arg.method;

		switch ( arg.dim ) {
			case 1: 
				Param->N_final = Param->X_final;
				Param->ft_end = Param->twoX_final;
				break;
			case 2: 
				Param->N_final = Param->X_final * Param->Y_final;
				Param->ft_end = Param->twoX_final * Param->twoY_final;
				break;
			case 3: 
				Param->N_final = Param->X_final * Param->Y_final * Param->Z_final;
				Param->ft_end = Param->twoX_final * Param->twoY_final * Param->twoZ_final;
				break;
			case 4: 
				Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final;
				Param->ft_end = Param->twoX_final * Param->twoY_final * Param->twoZ_final * Param->twoT_final;
				break;
		}

		switch ( arg.dim ) {

			int	i;

			case 1:
				fftw_mats[0] = fftw_in  = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
				fftw_mats[1] = fftw_fft = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
				fftw_mats[2] = fftw_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
				fftw_mats[3] = fftw_res = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_in[i], 0.0 );

				if ( arg.IST == S ) {
					fftw_mats[4] = fftw_tmp2 = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
					for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_tmp2[i], 0.0 );
				}

				break;
			case 2: 
				fftw_mats[0] = fftw_2D_in  = fftw_malloc( Param->ft_end * sizeof( fftw_quart ) );
				fftw_mats[1] = fftw_2D_fft = fftw_malloc( Param->ft_end * sizeof( fftw_quart ) );
				fftw_mats[2] = fftw_2D_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_quart ) );
				fftw_mats[3] = fftw_2D_res = fftw_malloc( Param->ft_end * sizeof( fftw_quart ) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_in[i], 0.0 );

				if ( arg.IST == S ) {
					fftw_mats[4] = fftw_2D_tmp2 = fftw_malloc( Param->ft_end * sizeof( fftw_quart ) );
					for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_tmp2[i], 0.0 );
				}

				break;
			case 3: 
				fftw_mats[0] = fftw_3D_in  = fftw_malloc( Param->ft_end * sizeof( fftw_oct ) );
				fftw_mats[1] = fftw_3D_fft = fftw_malloc( Param->ft_end * sizeof( fftw_oct ) );
				fftw_mats[2] = fftw_3D_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_oct ) );
				fftw_mats[3] = fftw_3D_res = fftw_malloc( Param->ft_end * sizeof( fftw_oct ) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_in[i], 0.0 );

				if ( arg.IST == S ) {
					fftw_mats[4] = fftw_3D_tmp2 = fftw_malloc( Param->ft_end * sizeof( fftw_oct ) );
					for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_tmp2[i], 0.0 );
				}

				break;
			case 4: 
				fftw_mats[0] = fftw_4D_in  = fftw_malloc( Param->ft_end * sizeof( fftw_hex ) );
				fftw_mats[1] = fftw_4D_fft = fftw_malloc( Param->ft_end * sizeof( fftw_hex ) );
				fftw_mats[2] = fftw_4D_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_hex ) );
				fftw_mats[3] = fftw_4D_res = fftw_malloc( Param->ft_end * sizeof( fftw_hex ) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_in[i], 0.0 );

				if ( arg.IST == S ) {
					fftw_mats[4] = fftw_4D_tmp2 = fftw_malloc( Param->ft_end * sizeof( fftw_hex ) );
					for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_tmp2[i], 0.0 );
				}

				break;
		}
	}

	dummy_i = fread( fdata, sizeof( float ), 512, in_fp );

	if ( arg.hmsFILE == PHF ) switch ( arg.dim ) {
		case 1:	read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 2:	read_phf2phf_2D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 3: read_phf2phf_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 4: read_phf2phf_4D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
	}


	if ( arg.hmsFILE == DIRECT ) switch ( arg.dim ) {
		case 2:	read_pipe2pipe_direct_2D_header( fdata, &N_init, &N_iter, out_fp, res_fp, NULL, Param, &arg, NULL ); break;
		case 3:	read_phf2pipe_direct_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg ); break;
		case 4: read_phf2phf_direct_4D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
	}

	if ( arg.hmsFILE == PADDED ) switch ( arg.dim ) {
		case 1:	read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 2:	read_pipe2pipe_2D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
		case 3: read_pipe2pipe_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
//		case 3: read_pipe2phf_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg ); break;
		case 4: read_pipe2pipe_4D_header( fdata, &N_init, &N_iter, out_fp, res_fp, Param, &arg, NULL ); break;
	}

	if ( arg.hmsFILE == PADDED_DIRECT ) switch ( arg.dim ) {
		case 2:	read_pipe2pipe_direct_2D_header( fdata, &N_init, &N_iter, out_fp, res_fp, NULL, Param, &arg, NULL ); break;
		case 3: read_pipe2pipe_direct_3D_header( fdata, &N_init, &N_iter, out_fp, res_fp, NULL, Param, &arg, NULL ); break;
		case 4: read_pipe2pipe_direct_4D_header( fdata, &N_init, &N_iter, out_fp, res_fp, NULL, Param, &arg, NULL ); break;
	}
	
	Sampling.obtained.v = (int*) malloc( 4*Param->N_final * sizeof( int ) ); Sampling.obtained.n = 0;
	Sampling.missing.v = (int*) malloc( 4*Param->N_final * sizeof( int ) ); Sampling.missing.n = 0;

	Sampling.reject.v = (int*) malloc( 4*Param->N_final * sizeof( int ) ); Sampling.reject.n = 0;
	Sampling.odd_even.v = (int*) malloc( 4*Param->N_final * sizeof( int ) ); Sampling.odd_even.n = 0;
	All.v = (int*) malloc( 2*Param->N_final * sizeof( int ) ); All.n = 0;

	if ( arg.hmsFILE == PHF || arg.hmsFILE == DIRECT ) {

		Param->fn_end = Param->N_final - N_init;

		if ( arg.hmsFILE == PHF ) switch ( arg.dim ) {
			case 1: read_sampling( &Sampling, Param, &arg ); break;
			case 2: read_2D_sampling( &Sampling, Param, &arg ); break;
			case 3: read_3D_sampling( &Sampling, Param, &arg ); break;
			case 4: read_4D_sampling( &Sampling, Param, &arg ); break;
			default: {
				fprintf( stderr, "Unspecified case in read_sampling case statement in hmsIST.c\n" );
				exit( 1 );
			} break;
		}
		if ( arg.hmsFILE == DIRECT ) switch ( arg.dim ) {
			case 1: fprintf( stderr, "No reconstruction is necessarry for the direct dimension!\n");
				fprintf( stderr, "For reconstructing of HSQC-, COSY-spectra, etc, use -dim 2!\n");
				exit( 0 ) ; break;
			case 2: read_sampling_direct( &Sampling, Param, &arg ); break;
			case 3: read_2D_sampling_direct( &Sampling, Param, &arg ); break;
			case 4: read_3D_sampling_direct( &Sampling, Param, &arg ); break;
			default: {
				fprintf( stderr, "Unspecified case in read_sampling_direct case statement in hmsIST.c\n" );
				exit( 1 );
			} break;
		}


		if ( Sampling.reject.n ) { 
			N_init = N_init - Sampling.reject.n;
			Param->fn_end = Param->N_final - N_init;
			if ( Param->fn_end < 0 ) {
				fprintf( stderr, "Will not work with a final size smaller that initial; from file: %d, desired: %d!\n", N_init, Param->N_final );
				exit( 1 );
			}
		}


	}

	if ( arg.mult != arg.mult_default ) arg.i_mult = arg.e_mult = arg.mult;

	if ( arg.override_incr ) N_iter = arg.override_incr;
	for ( N = 0 ; N < N_iter ; N++ ) {

		int	i;
		int	n;
		int	nr = 0;
		int	iteration = 0;
		double	sum_r = 0.0; 
		double	sum_i = 0.0; 

		switch ( arg.dim ) {
			case 1: 
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_in[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_fft[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_res[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_tmp[i], 0.0 );
				break;
			case 2: 
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_in[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_fft[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_res[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_tmp[i], 0.0 );
				break;
			case 3: 
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_in[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_fft[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_res[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_tmp[i], 0.0 );
				break;
			case 4:
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_in[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_fft[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_res[i], 0.0 );
				for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_tmp[i], 0.0 );
				break;
		}

		if ( arg.hmsFILE == PHF ) switch ( arg.dim ) {
			case 1: 
				readPhf( in_fp , fftw_in, &N_init, Param, arg, 2, &Sampling ); break;
			case 2: 
				readPhf( in_fp , fftw_2D_in, &N_init, Param, arg, 2, &Sampling ); break;
			case 3: 
				readPhf( in_fp , fftw_3D_in, &N_init, Param, arg, 2, &Sampling ); 
				fprintf( stderr, "Input residual: %lf\n", residual_3D( fftw_3D_in, Param ) );
				break;
			case 4:
				readPhf( in_fp , fftw_4D_in, &N_init, Param, arg, 2, &Sampling ); break;
			default: {
				fprintf( stderr, "Unspecified case in readPhf case statement in hmsIST.c\n" );
				exit( 1 );
			} break;
		}

		if ( arg.hmsFILE == DIRECT ) switch ( arg.dim ) {
			case 2:
				readPipeDirect( in_fp, fftw_2D_in, &N_init, Param, arg, 2, &Sampling ); break;
			case 3: 
				readPhfDirect( in_fp, fftw_3D_in, &N_init, Param, arg, 2, &Sampling ); break;
			case 4: 
				readPhfDirect( in_fp, fftw_4D_in, &N_init, Param, arg, 2, &Sampling );  break;
			default: {
				fprintf( stderr, "Unspecified case in readPhfDirect case statement in hmsIST.c\n" );
				exit( 1 );
			} break;
		}



		Param->fn_end = Param->N_final - N_init;

		if ( arg.hmsFILE == PADDED ) {

			Sampling.obtained.n = 0; Sampling.missing.n = 0;
			Sampling.reject.n = 0; Sampling.odd_even.n = 0;
			All.n = 0;

			switch ( arg.dim ) {
				case 1:
					readPipe( in_fp, fftw_in, Param, arg );
					samplingFromZero( fftw_in, Param, arg, &Sampling );  break; 
				case 2:
					readPipe( in_fp, fftw_2D_in, Param, arg );
					samplingFromZero( fftw_2D_in, Param, arg, &Sampling ); break;
				case 3:
					readPipe( in_fp, fftw_3D_in, Param, arg );
					fprintf( stderr, "Input residual: %lf\n", residual_3D( fftw_3D_in, Param ) );
					samplingFromZero( fftw_3D_in, Param, arg, &Sampling ); break;
				case 4:
					readPipe( in_fp, fftw_4D_in, Param, arg );
					samplingFromZero( fftw_4D_in, Param, arg, &Sampling ); break;
			}
		}
		if ( arg.hmsFILE == PADDED_DIRECT ) {
			
			Sampling.obtained.n = 0; Sampling.missing.n = 0;
			Sampling.reject.n = 0; Sampling.odd_even.n = 0;
			All.n = 0;

			switch ( arg.dim ) {
				case 2:
					readPipeDirect( in_fp, fftw_2D_in, &N_init, Param, arg, 2, NULL );
 					samplingFromZero( fftw_2D_in, Param, arg, &Sampling );  break; 
 				case 3: 
 					readPipeDirect( in_fp, fftw_3D_in, &N_init, Param, arg, 2, NULL );
 					samplingFromZero( fftw_3D_in, Param, arg, &Sampling );  break; 
 				case 4: 
 					readPipeDirect( in_fp, fftw_4D_in, &N_init, Param, arg, 2, NULL );
					samplingFromZero( fftw_4D_in, Param, arg, &Sampling );  break; 
			}
		}

		switch ( arg.dim ) {
			case 1: if ( residual_1D( fftw_in, Param ) == 0 ) {
				fprintf( stderr, "Input file all zero!\n"); exit( 1 );
			} break;
			case 2: if ( residual_2D( fftw_2D_in, Param ) == 0 ) {
				fprintf( stderr, "Input file all zero!\n"); exit( 1 );
			} break;
			case 3: if ( residual_3D( fftw_3D_in, Param ) == 0 ) {
				fprintf( stderr, "Input file all zero!\n"); exit( 1 );
			} break;
			case 4: if ( residual_4D( fftw_4D_in, Param ) == 0 ) {
				fprintf( stderr, "Input file all zero!\n"); exit( 1 );
			} break;
		}

		istLoop( fftw_mats, Sampling, &All, l2r_fp, N, N_iter, N_init, arg, Param );

		switch ( arg.dim ) {
			case 1: {
//				 fftw_in = fftw_mats[0];
//				 fftw_fft = fftw_mats[1];
//				 fftw_tmp = fftw_mats[2];
//				 fftw_res = fftw_mats[3];
//				 fftw_tmp2 = fftw_mats[4];
				writePipe( out_fp , fftw_tmp, Param, arg ); 
				if ( res_fp ) writePipe( res_fp , fftw_res, Param, arg );
			} break;

			case 2:	{
//				 fftw_2D_in = fftw_mats[0];
//				 fftw_2D_fft = fftw_mats[1];
//				 fftw_2D_tmp = fftw_mats[2];
//				 fftw_2D_res = fftw_mats[3];
//				 fftw_2D_tmp2 = fftw_mats[4];
				if ( arg.hmsFILE == PHF ) {
					writePhf( out_fp , fftw_2D_tmp, Param, arg, 2, NULL ); 
					if ( res_fp ) writePhf( res_fp , fftw_2D_res, Param, arg, 2, NULL );
				}
				else {
					writePipe( out_fp , fftw_2D_tmp, Param, arg ); 
					if ( res_fp ) writePipe( res_fp , fftw_2D_res, Param, arg );
				}
			} break;

			case 3: {
//				 fftw_3D_in = fftw_mats[0];
//				 fftw_3D_fft = fftw_mats[1];
//				 fftw_3D_tmp = fftw_mats[2];
//				 fftw_3D_res = fftw_mats[3];
//				 fftw_3D_tmp2 = fftw_mats[4];
//				if ( arg.hmsFILE == PHF ) {
                                	//writePhf( out_fp , fftw_3D_tmp, Param, arg, 2, NULL ); 
                                	//if ( res_fp ) writePhf( res_fp , fftw_3D_res, Param, arg, 2, NULL );
				//}
				//else {
					//writePipe( out_fp , fftw_3D_tmp, Param, arg ); 
					//if ( res_fp ) writePipe( res_fp , fftw_3D_res, Param, arg );
				//}
                         } break;

			case 4: {
//				 fftw_4D_in = fftw_mats[0];
//				 fftw_4D_fft = fftw_mats[1];
//				 fftw_4D_tmp = fftw_mats[2];
//				 fftw_4D_res = fftw_mats[3];
//				 fftw_4D_tmp2 = fftw_mats[4];
if (arg.debug) {
        int     a;
        for( a = 0; a < Param->T_final ; a++ ) {
                int     c = coord2( a , 0 , 0 , 0 , Param );
                fprintf( stderr, "%e ; ", fftw_4D_in[c][0][0][0][0]);
        }
        fprintf( stderr, "\n");
        for( a = 0; a < Param->T_final ; a++ ) {
                int     c = coord2( a , 0 , 0 , 0 , Param );
                fprintf( stderr, "%e ; ", fftw_4D_fft[c][0][0][0][0]);
        }
        fprintf( stderr, "\n");
        for( a = 0; a < Param->T_final ; a++ ) {
                int     c = coord2( a , 0 , 0 , 0 , Param );
                fprintf( stderr, "%e ; ", fftw_4D_tmp[c][0][0][0][0]);
        }
        fprintf( stderr, "\n");
        for( a = 0; a < Param->T_final ; a++ ) {
                int     c = coord2( a , 0 , 0 , 0 , Param );
                fprintf( stderr, "%e ; ", fftw_4D_res[c][0][0][0][0]);
        }
        fprintf( stderr, "\n");
}
				if ( arg.hmsFILE == PHF || arg.hmsFILE == DIRECT ) {
                                	writePhf( out_fp , fftw_4D_tmp, Param, arg, 2, NULL ); 
                                	if ( res_fp ) writePhf( res_fp , fftw_4D_res, Param, arg, 2, NULL );
				}
				else {
					writePipe( out_fp , fftw_4D_tmp, Param, arg ); 
					if ( res_fp ) writePipe( res_fp , fftw_4D_res, Param, arg );
				}
			} break;

			default: {
				
			} break;
		}

	}

}
