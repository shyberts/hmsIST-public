#include "util.h"

#include "args.h"
#include "readheader_phf2phf.h"
#include "readheader_util.h"

void	read_phf2phf_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

if( a->debug ) fprintf( stderr, "Enter read_phf2phf_2D_header\n" );

	*N_iter = 1;

	*N_init = fdata[FDSIZE];
	if ( *N_init != 4 || fdata[FDDIMCOUNT] < 2.0 ) {
		fprintf( stderr, " x dimension must be real and have 4 data points\n" );
		fprintf( stderr, " y dimension must be real and have data points\n" );
		exit( 2 );
	} 
	if ( fdata[FDDIMCOUNT] > 1.0 ) *N_init  = fdata[FDSPECNUM];
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter  = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	fdata[FDSPECNUM] = a->X_final * a->Y_final;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( Sampling ) fdata[FDSPECNUM] = Sampling->obtained.n;
// %%%
	if ( a->fft_partial ) {
		if ( a->fixY != NO_FIX ) { 

			args2param( Param, a );
			ppm2pointY( fdata, a, Param ) ;

			if ( a->fixX != NO_FIX ) { 
				ppm2pointX( fdata, a, Param ) ;
			}
		}
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );

	fflush( NULL );
}

void	read_phf2phf_direct_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

if( a->debug ) fprintf( stderr, "Enter read_phf2phf_direct_3D_header\n" );
	*N_iter = 1;

	if ( fdata[FDSPECNUM] != 4 || fdata[FDDIMCOUNT] < 3.0 ) {
		fprintf( stderr, " y dimension must be real and have 4 data points\n" );
		fprintf( stderr, " z dimension must be real and have data points\n" );
		exit( 2 );
	} 
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_init  = fdata[FDSIZE]*fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	fdata[FDF3SIZE] = a->Y_final * a->Z_final;
	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( Sampling ) fdata[FDF3SIZE] = Sampling->obtained.n;

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	fflush( NULL );
}


void	read_phf2phf_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

 fprintf( stderr, "Enter read_phf2phf_3D_header\n" );
	*N_iter = 1;

	int	no_phase = fdata[FDSIZE];

	if ( no_phase != 8 || fdata[quadstate(fdata,2)] != FD_REAL || fdata[quadstate(fdata,1)] != FD_REAL ) {
		fprintf( stderr, " input x dimension must be real(%d) (is %d) and have 8 data points (has:%d) \n", (int) FD_REAL, (int) fdata[quadstate(fdata,2)], no_phase );
		fprintf( stderr, " input y dimension must be real(%d) (is %d) and have data points (has %d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,1)], (int) fdata[FDSPECNUM] );
		exit( 2 );
	} 
	if ( fdata[FDDIMCOUNT] > 1.0 ) *N_init  = fdata[FDSPECNUM];
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter  = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	fdata[FDSPECNUM] = a->X_final * a->Y_final * a->Z_final;
	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( Sampling ) fdata[FDSPECNUM] = Sampling->obtained.n;

// %%%
	if ( a->fft_partial ) {
		if ( a->fixZ != NO_FIX ) { 
		
			args2param( Param, a );
			ppm2pointZ( fdata, a, Param ) ;

			if ( a->fixY != NO_FIX ) { 
				ppm2pointY( fdata, a, Param ) ;

				if ( a->fixX != NO_FIX ) { 
					ppm2pointX( fdata, a, Param ) ;
				}
			}
		}
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	fflush( NULL );
}

void	read_phf2phf_direct_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

 fprintf( stderr, "Enter read_phf2phf_direct_4D_header\n" );
fprintf( stderr, "Param = 0x%p\n", Param );
		fprintf( stderr, " fdata[FDDIMCOUNT] = %f, fdata[FDF3SIZE] = %f\n", fdata[FDDIMCOUNT], fdata[FDF3SIZE] );
	*N_iter = 1;

	int	no_phase = 0;

	no_phase = fdata[FDSPECNUM];
	if ( no_phase != 8 || fdata[quadstate(fdata,2)] != FD_REAL || fdata[quadstate(fdata,3)] != FD_REAL || fdata[quadstate(fdata,1)] != FD_COMPLEX) {

		fprintf( stderr, " input x dimension must be complex(%d) (is %d) and have data points (has:%d)\n", (int) FD_COMPLEX, (int) fdata[quadstate(fdata,1)], (int) fdata[FDSIZE] );
		fprintf( stderr, " input y dimension must be real(%d) (is %d) and have 8 data points (has:%d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,2)], no_phase );
		fprintf( stderr, " input z dimension must be real(%d) (is %d) and have data points (has %d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,3)], (int) fdata[FDF3SIZE] );
		exit( 2 );
	} 

	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_init  = (int) (fdata[FDSIZE]*fdata[FDF3SIZE]);
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

fprintf( stderr, "*N_init = %d (= %f * %f ), *N_iter = %d\n", *N_init, fdata[FDSIZE], fdata[FDF3SIZE], *N_iter );

	fdata[FDF3SIZE] = a->Y_final * a->Z_final * a->T_final;
	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

fprintf( stderr, "X_init\n" );
	Param->X_init = (int) fdata[FDSIZE];
fprintf( stderr, "Y_init\n" );
	Param->Y_init = (int)fdata[FDSPECNUM] / 2;
fprintf( stderr, "Z_init\n" );
	Param->Z_init = (int)fdata[FDF3SIZE] / 2;
fprintf( stderr, "T_init\n" );
	Param->T_init = (int)fdata[FDF4SIZE] / 2;

fprintf( stderr, "fdata[FDSIZE] = %f, fdata[FDSIZE] = %f, fdata[FDSIZE] = %f, fdata[FDSIZE] = %f\n", (float) Param->X_init, (float) Param->Y_init, (float) Param->Z_init, (float) Param->T_init );

	if ( Sampling ) fdata[FDF3SIZE] = Sampling->obtained.n;

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	fflush( NULL );
 fprintf( stderr, "Exiting read_phf2phf_direct_4D_header\n" );
}

void	read_phf2phf_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

 fprintf( stderr, "Enter read_phf2phf_4D_header\n" );
	*N_iter = 1;

	*N_init = fdata[FDSIZE];
	if ( *N_init != 16 || fdata[FDDIMCOUNT] < 2.0 ) {
		fprintf( stderr, " x dimension must be real and have 16 data points\n" );
		fprintf( stderr, " y dimension must be real and have data points\n" );
		exit( 2 );
	} 

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	Param->T_init = fdata[FDF4SIZE] / 2;

	if ( fdata[FDDIMCOUNT] > 1.0 ) *N_init  = fdata[FDSPECNUM];
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter  = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	fdata[FDSPECNUM] = Param->N_final;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}	
// %%%
	if ( a->fft_partial ) {
		if ( a->fixT != NO_FIX ) {

			args2param( Param, a);
			ppm2pointT( fdata, a, Param );

			if ( a->fixZ != NO_FIX ) { 
				ppm2pointZ( fdata, a, Param ) ;

				if ( a->fixY != NO_FIX ) { 
					ppm2pointY( fdata, a, Param ) ;

					if ( a->fixX != NO_FIX ) { 
						ppm2pointX( fdata, a, Param ) ;
					}
				}
			}
		}
	}

	if ( Sampling ) fdata[FDSPECNUM] = Sampling->obtained.n;

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	fflush( NULL );
}

