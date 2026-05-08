#include "util.h"
#include "args_phf2pipe.h"
#include "readheader_pipe2pipe.h"
#include "readheader.h"
#include "readphf.h"
#include "sampling.h"
#include "writepipe.h"


int	main( int argc, char* *argv)
{
	fftw_complex	*fftw_in = NULL;
	fftw_quart	*fftw_2D_in = NULL;
	fftw_oct	*fftw_3D_in = NULL;
	fftw_hex	*fftw_4D_in = NULL;

	fftw_quart	*fftw_2D_xp = NULL;
	fftw_quart	*fftw_2D_yp = NULL;

	fftw_oct	*fftw_3D_xp = NULL;
	fftw_oct	*fftw_3D_yp = NULL;
	fftw_oct	*fftw_3D_zp = NULL;

	fftw_hex	*fftw_4D_xp = NULL;
	fftw_hex	*fftw_4D_yp = NULL;
	fftw_hex	*fftw_4D_zp = NULL;
	fftw_hex	*fftw_4D_tp = NULL;

	FILE		*in_fp = stdin;
	FILE		*out_fp = stdout;

	FILE		*out_xp = NULL;
	FILE		*out_yp = NULL;
	FILE		*out_zp = NULL;
	FILE		*out_tp = NULL;
	int		N, N_iter = 0;
	int		N_init = 0;
	int		i;
	int		dummy_i = 0;

	float		fdata[512];

	sampling_t	Sampling;

	param_t		*Param;
	arg_t		arg;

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

        if ( strcmp( arg.xp_name, "" ) ) {
                if ( (out_xp = fopen( arg.xp_name, "w")) == NULL ) {
                        fprintf( stderr, "Cannot write file %s!\n", arg.xp_name );
                        exit( 1 );
                }
        }

        if ( strcmp( arg.yp_name, "" ) ) {
                if ( (out_yp = fopen( arg.yp_name, "w")) == NULL ) {
                        fprintf( stderr, "Cannot write file %s!\n", arg.yp_name );
                        exit( 1 );
                }
        }

        if ( strcmp( arg.zp_name, "" ) ) {
                if ( (out_zp = fopen( arg.zp_name, "w")) == NULL ) {
                        fprintf( stderr, "Cannot write file %s!\n", arg.zp_name );
                        exit( 1 );
                }
        }

        if ( strcmp( arg.tp_name, "" ) ) {
                if ( (out_tp = fopen( arg.tp_name, "w")) == NULL ) {
                        fprintf( stderr, "Cannot write file %s!\n", arg.tp_name );
                        exit( 1 );
                }
        }

	dummy_i = fread( fdata, sizeof( float ), 512, in_fp );

	if ( arg.user ) {
		float check = fdata[FDUSER1];
		if ( check != 0xfe ) {
			fprintf( stderr, "-user option not set correctly!\n" ); exit(0);
		}
		arg.dim = fdata[FDUSER2];
	        if ( arg.dim < 1 || arg.dim > 4 ) {
			fprintf( stderr, "-dim cannot be less than 1 or greater than 4!\n" ); exit(0);
		}
		arg.X_final = fdata[FDUSER3];
		arg.Y_final = fdata[FDUSER4];
		arg.Z_final = fdata[FDUSER5];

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
		case 1: Param->N_final = Param->X_final;
			Param->ft_end = 2*Param->N_final;
			break;
		case 2: Param->N_final = Param->X_final * Param->Y_final;
			Param->ft_end = 4*Param->N_final;
			break;
		case 3: Param->N_final = Param->X_final * Param->Y_final * Param->Z_final;
			Param->ft_end = 8*Param->N_final;
			break;
		case 4: Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final;
			Param->ft_end = 16*Param->N_final;
			break;
	}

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

	sampling_t *sampling = Sampling.obtained.n == 0 ? NULL : &(Sampling);


	switch ( arg.dim ) {
		case 1: read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, NULL, Param, &arg, NULL );
			break;
		case 2: read_phf2pipe_2D_header( fdata, &N_init, &N_iter, out_fp, &arg );
			if ( out_xp ) wx_header( fdata, out_xp, 2, &arg );
			if ( out_yp ) wy_header( fdata, out_yp, 2, &arg );
			break;
		case 3: read_phf2pipe_3D_header( fdata, &N_init, &N_iter, out_fp, &arg );
			if ( out_xp ) wx_header( fdata, out_xp, 4, &arg );
			if ( out_yp ) wy_header( fdata, out_yp, 4, &arg );
			if ( out_zp ) wz_header( fdata, out_zp, 4, &arg );
			break;
		case 4: read_phf2pipe_4D_header( fdata, &N_init, &N_iter, out_fp, &arg );
			if ( out_xp ) wx_header( fdata, out_xp, 8, &arg );
			if ( out_yp ) wy_header( fdata, out_yp, 8, &arg );
			if ( out_zp ) wz_header( fdata, out_zp, 8, &arg );
			if ( out_tp ) wt_header( fdata, out_tp, 8, &arg );
			break;
	}

	switch ( arg.dim ) {
		case 1: fftw_in  = malloc( Param->ft_end * sizeof( fftw_complex ) ); break;
		case 2: fftw_2D_in  = malloc( Param->ft_end * sizeof( fftw_quart ) ); break;
		case 3: fftw_3D_in  = malloc( Param->ft_end * sizeof( fftw_oct ) ); break;
		case 4: fftw_4D_in  = malloc( Param->ft_end * sizeof( fftw_hex ) ); break;
	}

	switch ( arg.dim ) {
		case 2:	if ( out_xp ) fftw_2D_xp = malloc( N_iter*Param->X_final * sizeof( fftw_quart ) ) ;
			if ( out_yp ) fftw_2D_yp = malloc( N_iter*Param->Y_final * sizeof( fftw_quart ) ) ;
			break;
		case 3:	if ( out_xp ) fftw_3D_xp = malloc( N_iter*Param->X_final * sizeof( fftw_oct ) ) ;
			if ( out_yp ) fftw_3D_yp = malloc( N_iter*Param->Y_final * sizeof( fftw_oct ) ) ;
			if ( out_zp ) fftw_3D_zp = malloc( N_iter*Param->Z_final * sizeof( fftw_oct ) ) ;
			break;
		case 4:	if ( out_xp ) fftw_4D_xp = malloc( N_iter*Param->X_final * sizeof( fftw_hex ) ) ;
			if ( out_yp ) fftw_4D_yp = malloc( N_iter*Param->Y_final * sizeof( fftw_hex ) ) ;
			if ( out_zp ) fftw_4D_zp = malloc( N_iter*Param->Z_final * sizeof( fftw_hex ) ) ;
			if ( out_tp ) fftw_4D_tp = malloc( N_iter*Param->T_final * sizeof( fftw_hex ) ) ;
			break;
	}
	switch ( arg.dim ) {
		case 1: for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_in[i], 0.0 ); break;
		case 2: for ( i = 0 ; i < Param->ft_end ; i++ ) setS_2D( fftw_2D_in[i], 0.0 ); break;
		case 3: for ( i = 0 ; i < Param->ft_end ; i++ ) setS_3D( fftw_3D_in[i], 0.0 ); break;
		case 4: for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_in[i], 0.0 ); break;
	}
			
	if ( arg.override_incr ) N_iter = arg.override_incr;


	for ( N = 0 ; N < N_iter ; N++ ) {

		int	x, y, z, t;

		switch ( arg.dim ) {
			case 1: readPhf( in_fp, (void*) fftw_in, &N_init, Param, arg, 2, sampling ); break;
			case 2: readPhf( in_fp, (void*) fftw_2D_in, &N_init, Param, arg, 2, sampling ); break;
			case 3: readPhf( in_fp, (void*) fftw_3D_in, &N_init, Param, arg, 2, sampling ); break;
			case 4: readPhf( in_fp, (void*) fftw_4D_in, &N_init, Param, arg, 2, sampling ); break;
		}

		switch ( arg.dim ) {
			case 2: {
				if ( out_xp ) for ( x = 0 ; x < Param->X_final ; x++ ) set_2D( fftw_2D_in[coord2( 0, 0, 0, x, Param )], fftw_2D_xp[(N*Param->X_final + x)] );
				if ( out_yp ) for ( y = 0 ; y < Param->Y_final ; y++ ) set_2D( fftw_2D_in[coord2( 0, 0, y, 0, Param )], fftw_2D_yp[(N*Param->Y_final + y)] );
			} break;
			case 3: {
				if ( out_xp ) for ( x = 0 ; x < Param->X_final ; x++ ) set_3D( fftw_3D_in[coord2( 0, 0, 0, x, Param )], fftw_3D_xp[(N*Param->X_final + x)] );
				if ( out_yp ) for ( y = 0 ; y < Param->Y_final ; y++ ) set_3D( fftw_3D_in[coord2( 0, 0, y, 0, Param )], fftw_3D_yp[(N*Param->Y_final + y)] );
				if ( out_zp ) for ( z = 0 ; z < Param->Z_final ; z++ ) set_3D( fftw_3D_in[coord2( 0, z, 0, 0, Param )], fftw_3D_zp[(N*Param->Z_final + z)] );
			} break;
			case 4: {
				if ( out_xp ) for ( x = 0 ; x < Param->X_final ; x++ ) set_4D( fftw_4D_in[coord2( 0, 0, 0, x, Param )], fftw_4D_xp[(N*Param->X_final + x)] );
				if ( out_yp ) for ( y = 0 ; y < Param->Y_final ; y++ ) set_4D( fftw_4D_in[coord2( 0, 0, y, 0, Param )], fftw_4D_yp[(N*Param->Y_final + y)] );
				if ( out_zp ) for ( z = 0 ; z < Param->Z_final ; z++ ) set_4D( fftw_4D_in[coord2( 0, z, 0, 0, Param )], fftw_4D_zp[(N*Param->Z_final + z)] );
				if ( out_tp ) for ( t = 0 ; t < Param->T_final ; z++ ) set_4D( fftw_4D_in[coord2( t, 0, 0, 0, Param )], fftw_4D_tp[(N*Param->T_final + t)] );
			} break;
		}

		switch ( arg.dim ) {
			case 1: writePipe( out_fp, (void*) fftw_in, Param, arg ); break;
			case 2: writePipe( out_fp, (void*) fftw_2D_in, Param, arg ); break;
			case 3: writePipe( out_fp, (void*) fftw_3D_in, Param, arg ); break;
			case 4: writePipe( out_fp, (void*) fftw_4D_in, Param, arg ); break;
		}		


		fflush( NULL );
	
	}

	switch ( arg.dim ) {
		case 2: {
			if ( out_xp ) writeProjPipe( 'x', out_xp, (void*) fftw_2D_xp, N_iter, Param, arg );
			if ( out_yp ) writeProjPipe( 'y', out_yp, (void*) fftw_2D_yp, N_iter, Param, arg );
		} break;
		case 3: {
			if ( out_xp ) writeProjPipe( 'x', out_xp, (void*) fftw_3D_xp, N_iter, Param, arg );
			if ( out_yp ) writeProjPipe( 'y', out_yp, (void*) fftw_3D_yp, N_iter, Param, arg );
			if ( out_zp ) writeProjPipe( 'z', out_zp, (void*) fftw_3D_zp, N_iter, Param, arg );
		} break;
		case 4: {
			if ( out_xp ) writeProjPipe( 'x', out_xp, (void*) fftw_4D_xp, N_iter, Param, arg );
			if ( out_yp ) writeProjPipe( 'y', out_yp, (void*) fftw_4D_yp, N_iter, Param, arg );
			if ( out_zp ) writeProjPipe( 'z', out_zp, (void*) fftw_4D_zp, N_iter, Param, arg );
			if ( out_tp ) writeProjPipe( 't', out_tp, (void*) fftw_4D_tp, N_iter, Param, arg );
		} break;
	}

}
