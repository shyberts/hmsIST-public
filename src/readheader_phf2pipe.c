#include "util.h"

#include "args.h"
#include "readheader_util.h"
#include "readheader_phf2pipe.h"

void	read_phf2pipe_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, const arg_t *a ) {
	int	no_phase = 0;

if( a->debug ) fprintf( stderr, "Enter read_phf2pipe_2D_header\n" );

	no_phase = (int) fdata[FDSIZE];
	if ( no_phase != 4 || fdata[quadstate(fdata,1)] != FD_REAL || fdata[quadstate(fdata,2)] != FD_REAL ) {
		fprintf( stderr, " input x dimension must be real(%d) (is %d) and have 4 data points (has:%d) \n", (int) FD_REAL, (int) fdata[quadstate(fdata,2)], no_phase );
		fprintf( stderr, " input y dimension must be real(%d) (is %d) and have data points (has %d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,1)], (int) fdata[FDSPECNUM] );
		exit( 2 );
	} 
	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 1.0 ) *N_init  = fdata[FDSPECNUM];
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter  = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	if ( !strcmp( a->file_name, "" ) )
		if ( *N_init != a->X_final * a->Y_final ) {
                	fprintf( stderr, " input y (%d) must be equal output x (%d) times output y (%d)\n", *N_init, a->X_final, a->Y_final);
                	exit( 3 );
        	}


	{
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		header[FDSIZE] = a->X_final;
		header[apodstate(fdata,1)] = a->X_final;
		header[quadstate(fdata,1)] = FD_COMPLEX;

		header[FDSPECNUM] = 2*a->Y_final;
		header[apodstate(fdata,2)] = a->Y_final;
		header[quadstate(fdata,2)] = FD_COMPLEX;

		header[FDQUADFLAG] = FD_COMPLEX;

		fwrite( header, sizeof( float ), 512, out_fp );
	}
}

void	read_phf2pipe_direct_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a ) {
	int	no_phase = 0;

if( a->debug ) fprintf( stderr, "Enter read_phf2pipe_direct_3D_header\n" );

	no_phase = fdata[FDSPECNUM];
	if ( no_phase != 4 || fdata[quadstate(fdata,2)] != FD_REAL || fdata[quadstate(fdata,3)] != FD_REAL || fdata[quadstate(fdata,1)] != FD_COMPLEX) {

		fprintf( stderr, " input x dimension must be complex(%d) (is %d) and have data points (has:%d)\n", (int) FD_COMPLEX, (int) fdata[quadstate(fdata,1)], (int) fdata[FDSIZE] );
		fprintf( stderr, " input y dimension must be real(%d) (is %d) and have 4 data points (has:%d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,2)], no_phase );
		fprintf( stderr, " input z dimension must be real(%d) (is %d) and have data points (has %d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,3)], (int) fdata[FDF3SIZE] );
		exit( 2 );
	} 
	*N_iter = 1;
	*N_init  = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter  = fdata[FDSIZE];

	if ( !strcmp( a->file_name, "" ) )
		if ( *N_init != a->Y_final * a->Z_final) {
                	fprintf( stderr, " input x*z (%d) must be equal output y (%d) times output z (%d)\n", *N_init, a->Y_final, a->Z_final );
                	exit( 3 );
        	}

	{
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		header[FDSIZE] = a->X_final;
		header[apodstate(fdata,1)] = a->X_final;
		header[quadstate(fdata,1)] = FD_COMPLEX;
		header[ftstate(fdata,1)] = 0;

		header[FDSPECNUM] = 2*a->Y_final;
		header[apodstate(fdata,2)] = a->Y_final;
		header[quadstate(fdata,2)] = FD_COMPLEX;
		header[ftstate(fdata,2)] = 0;

		header[FDF3SIZE] = 2*a->Z_final;
		header[apodstate(fdata,3)] = a->Z_final;
		header[quadstate(fdata,3)] = FD_COMPLEX;
		header[ftstate(fdata,3)] = 0;


		header[FDQUADFLAG] = FD_COMPLEX;

		fwrite( header, sizeof( float ), 512, out_fp );
		if ( res_fp ) fwrite( header, sizeof( float ), 512, res_fp );
	}
	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	Param->T_init = fdata[FDF4SIZE] / 2;
}

void	read_phf2pipe_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, const arg_t *a ) {
	int	no_phase = 0;

 fprintf( stderr, "Enter read_phf2pipe_3D_header\n" );

	no_phase = fdata[FDSIZE];
	if ( no_phase != 8 || fdata[quadstate(fdata,1)] != FD_REAL || fdata[quadstate(fdata,2)] != FD_REAL ) {
		fprintf( stderr, " input x dimension must be real(%d) (is %d) and have 8 data points (has:%d) \n", (int) FD_REAL, (int) fdata[quadstate(fdata,2)], no_phase );
		fprintf( stderr, " input y dimension must be real(%d) (is %d) and have data points (has %d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,1)], (int) fdata[FDSPECNUM] );
		exit( 2 );
	} 
	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 1.0 ) *N_init  = fdata[FDSPECNUM];
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter  = fdata[FDF3SIZE];

	if ( !strcmp( a->file_name, "" ) )
		if ( *N_init != a->X_final * a->Y_final * a->Z_final) {
                	fprintf( stderr, " input y (%d) must be equal output x (%d) times output y (%d) times output z (%d)\n", *N_init, a->X_final, a->Y_final, a->Z_final );
                	exit( 3 );
        	}

	{
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		header[FDDIMCOUNT] += 1;

		header[FDF4SIZE] = fdata[FDF3SIZE];
		header[apodstate(fdata,4)] = fdata[apodstate(fdata,3)];
		header[quadstate(fdata,4)] = fdata[quadstate(fdata,3)];
		header[swstate(fdata,4)] = fdata[swstate(fdata,3)];
		header[obsstate(fdata,4)] = fdata[obsstate(fdata,3)];
		header[origstate(fdata,4)] = fdata[origstate(fdata,3)];
		header[lbl0state(fdata,4)] = fdata[lbl0state(fdata,3)];
		header[lbl1state(fdata,4)] = fdata[lbl1state(fdata,3)];
		header[ftstate(fdata,4)] = fdata[ftstate(fdata,3)];
		
		header[FDSIZE] = a->X_final;
		header[apodstate(fdata,1)] = a->X_final;
		header[quadstate(fdata,1)] = FD_COMPLEX;
		header[ftstate(fdata,1)] = 0;

		header[FDSPECNUM] = 2*a->Y_final;
		header[apodstate(fdata,2)] = a->Y_final;
		header[quadstate(fdata,2)] = FD_COMPLEX;
		header[ftstate(fdata,2)] = 0;

		header[FDF3SIZE] = 2*a->Z_final;
		header[apodstate(fdata,3)] = a->Z_final;
		header[quadstate(fdata,3)] = FD_COMPLEX;
		header[ftstate(fdata,3)] = 0;
		header[swstate(fdata,3)] = fdata[swstate(fdata,4)];
		header[obsstate(fdata,3)] = fdata[obsstate(fdata,4)];
		header[origstate(fdata,3)] = fdata[origstate(fdata,4)];
		header[lbl0state(fdata,3)] = fdata[lbl0state(fdata,4)];
		header[lbl1state(fdata,3)] = fdata[lbl1state(fdata,4)];


		header[FDQUADFLAG] = FD_COMPLEX;

		fwrite( header, sizeof( float ), 512, out_fp );
	}
}

void	read_phf2pipe_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, const arg_t *a ) {
	int	no_phase = 0;

 fprintf( stderr, "Enter read_phf2pipe_4D_header\n" );

	no_phase = fdata[FDSIZE];
	if ( no_phase != 16 || fdata[quadstate(fdata,1)] != FD_REAL || fdata[quadstate(fdata,2)] != FD_REAL ) {
		fprintf( stderr, " input x dimension must be real(%d) (is %d) and have 16 data points (has:%d) \n", (int) FD_REAL, (int) fdata[quadstate(fdata,2)], no_phase );
		fprintf( stderr, " input y dimension must be real(%d) (is %d) and have data points (has %d)\n", (int) FD_REAL, (int) fdata[quadstate(fdata,1)], (int) fdata[FDSPECNUM] );
		exit( 2 );
	} 
	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 1.0 ) *N_init  = fdata[FDSPECNUM];
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter  = fdata[FDF3SIZE];

	if ( !strcmp( a->file_name, "" ) )
		if ( *N_init != a->X_final * a->Y_final * a->Z_final * a->T_final) {
                	fprintf( stderr, " input y (%d) must be equal output x (%d) times output y (%d) times output z (%d)\n", *N_init, a->X_final, a->Y_final, a->Z_final );
                	exit( 3 );
        	}

	{
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		header[FDDIMCOUNT] += 2;

//		header[FDF4SIZE] = fdata[FDF3SIZE];
//		header[apodstate(fdata,4)] = fdata[apodstate(fdata,3)];
//		header[quadstate(fdata,4)] = fdata[quadstate(fdata,3)];
//		header[swstate(fdata,4)] = fdata[swstate(fdata,3)];
//		header[obsstate(fdata,4)] = fdata[obsstate(fdata,3)];
//		header[origstate(fdata,4)] = fdata[origstate(fdata,3)];
//		header[lbl0state(fdata,4)] = fdata[lbl0state(fdata,3)];
//		header[lbl1state(fdata,4)] = fdata[lbl1state(fdata,3)];
//		header[ftstate(fdata,4)] = fdata[ftstate(fdata,3)];
		
		header[FDSIZE] = a->X_final;
		header[apodstate(fdata,1)] = a->X_final;
		header[quadstate(fdata,1)] = FD_COMPLEX;
		header[ftstate(fdata,1)] = 0;

		header[FDSPECNUM] = 2*a->Y_final;
		header[apodstate(fdata,2)] = a->Y_final;
		header[quadstate(fdata,2)] = FD_COMPLEX;
		header[ftstate(fdata,2)] = 0;

		header[FDF3SIZE] = 2*a->Z_final;
		header[apodstate(fdata,3)] = a->Z_final;
		header[quadstate(fdata,3)] = FD_COMPLEX;
		header[ftstate(fdata,3)] = 0;

		header[FDF4SIZE] = 2*a->T_final;
		header[apodstate(fdata,4)] = a->T_final;
		header[quadstate(fdata,4)] = FD_COMPLEX;
		header[ftstate(fdata,4)] = 0;
		header[swstate(fdata,4)] = fdata[swstate(fdata,4)];


		header[FDQUADFLAG] = FD_COMPLEX;

		fwrite( header, sizeof( float ), 512, out_fp );
	}
}

