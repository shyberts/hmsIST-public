#include "util.h"

#include "args.h"
#include "readheader_util.h"
#include "readheader_pipe2phf.h"


void	read_pipe2phf_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a ) {

if( a->debug ) fprintf( stderr, "Enter read_pipe2phf_2D_header\n" );
	*N_iter = 1;

	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX || fdata[quadstate(fdata,2)] != FD_COMPLEX ) {
		fprintf( stderr, " both x and y dimensions have to be complex\n" );
		exit( 2 );
	} 
	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	Param->T_init = fdata[FDF4SIZE] / 2;

	Param->X_final = fdata[FDSIZE];

	if ( fdata[FDDIMCOUNT] > 1.0 )  Param->Y_final = fdata[FDSPECNUM] / 2;
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter  = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	Param->twoX_final = 2*Param->X_final;
	Param->twoY_final = 2*Param->Y_final;

	Param->N_final = *N_init = Param->X_final * Param->Y_final;
	Param->ft_end = 4*Param->N_final;

	{

		int     i;
                float   header[512];
                for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];
		
		header[FDSIZE] = 4;
		header[apodstate(fdata,1)] = 4;
		header[quadstate(fdata,1)] = FD_REAL;

		header[FDSPECNUM] = *N_init;
		header[apodstate(fdata,2)] = *N_init;
		header[quadstate(fdata,2)] = FD_REAL;

		header[FDQUADFLAG] = FD_REAL;

		fwrite( header, sizeof( float ), 512, out_fp );

		if ( res_fp ) fwrite( header, sizeof( float ), 512, res_fp );

	}
	fflush( NULL );
}


void	read_pipe2phf_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *arg ) {

	*N_iter = 1;

	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX || fdata[quadstate(fdata,2)] != FD_COMPLEX || fdata[quadstate(fdata,3)] != FD_COMPLEX ) {
		fprintf( stderr, " x, y and z dimensions have to be complex(%d) (is %d, %d, %d)\n", (int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)], (int) fdata[quadstate(fdata,2)], (int) fdata[quadstate(fdata,3)] );
		exit( 2 );
	} 

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	Param->T_init = fdata[FDF4SIZE] / 2;

	Param->X_final = fdata[FDSIZE];
	if ( fdata[FDDIMCOUNT] > 1.0 )  Param->Y_final  = fdata[FDSPECNUM] / 2;
	if ( fdata[FDDIMCOUNT] > 2.0 )  Param->Z_final  = fdata[FDF3SIZE]  / 2;
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter  *= fdata[FDF4SIZE];

	Param->twoX_final = 2*Param->X_final;
	Param->twoY_final = 2*Param->Y_final;
	Param->twoZ_final = 2*Param->Z_final;

	Param->N_final = *N_init = Param->X_final * Param->Y_final * Param->Z_final;;
	Param->ft_end = 8*Param->N_final;

	{
		int     i;
                float   header[512];
                for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];
		
		header[FDDIMCOUNT] -= 1;

		header[FDF3SIZE] = fdata[FDF4SIZE];
                header[apodstate(fdata,3)] = fdata[apodstate(fdata,4)];
		header[quadstate(fdata,3)] = fdata[quadstate(fdata,4)];
                header[swstate(fdata,3)] = fdata[swstate(fdata,4)];
                header[obsstate(fdata,3)] = fdata[obsstate(fdata,4)];
                header[origstate(fdata,3)] = fdata[origstate(fdata,4)];
                header[lbl0state(fdata,3)] = fdata[lbl0state(fdata,4)];
                header[lbl1state(fdata,3)] = fdata[lbl1state(fdata,4)];
                header[ftstate(fdata,3)] = fdata[ftstate(fdata,4)];

		
		header[FDSIZE] = 8;
		header[apodstate(fdata,1)] = 8;
		header[quadstate(fdata,1)] = FD_REAL;
		header[ftstate(fdata,1)] = 0;

		header[FDSPECNUM] = *N_init;
		header[apodstate(fdata,2)] = *N_init;
		header[quadstate(fdata,2)] = FD_REAL;
		header[ftstate(fdata,2)] = 0;

		header[FDF4SIZE] = 1;
                header[swstate(fdata,4)] = fdata[swstate(fdata,3)];
                header[obsstate(fdata,4)] = fdata[obsstate(fdata,3)];
                header[origstate(fdata,4)] = fdata[origstate(fdata,3)];
                header[lbl0state(fdata,4)] = fdata[lbl0state(fdata,3)];
                header[lbl1state(fdata,4)] = fdata[lbl1state(fdata,3)];

		header[FDQUADFLAG] = FD_REAL;

		fwrite( header, sizeof( float ), 512, out_fp );
		if ( res_fp ) fwrite( header, sizeof( float ), 512, res_fp );
	}

	fflush( NULL );
}

void	read_pipe2phf_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *arg ) {

fprintf( stderr, "Enter read_pipe2phf_4D_header\n" );
	*N_iter = 1;

	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX || fdata[quadstate(fdata,2)] != FD_COMPLEX || fdata[quadstate(fdata,3)] != FD_COMPLEX || fdata[quadstate(fdata,4)] != FD_COMPLEX ) {
		fprintf( stderr, " x, y, z and a dimensions have to be complex(%d) (is %d, %d, %d, %d)\n", (int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)], (int) fdata[quadstate(fdata,2)], (int) fdata[quadstate(fdata,3)], (int) fdata[quadstate(fdata,4)] );
		exit( 2 );
	} 

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	Param->T_init = fdata[FDF4SIZE] / 2;
	Param->U_init = fdata[FDF5SIZE] / 2;

	Param->X_final = fdata[FDSIZE];
	if ( fdata[FDDIMCOUNT] > 1.0 )  Param->Y_final  = fdata[FDSPECNUM] / 2;
	if ( fdata[FDDIMCOUNT] > 2.0 )  Param->Z_final  = fdata[FDF3SIZE]  / 2;
	if ( fdata[FDDIMCOUNT] > 3.0 )  Param->T_final  = fdata[FDF4SIZE]  / 2;
	if ( fdata[FDDIMCOUNT] > 4.0 )  *N_iter  *= fdata[FDF5SIZE]  / 2;
fprintf( stderr, "*N_iter = %d\n", *N_iter);

	Param->twoX_final = 2*Param->X_final;
	Param->twoY_final = 2*Param->Y_final;
	Param->twoZ_final = 2*Param->Z_final;
	Param->twoT_final = 2*Param->T_final;

	Param->N_final = *N_init = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final ;
	Param->ft_end = 16*Param->N_final;

	{
		int     i;
                float   header[512];
                for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];
		
		header[FDDIMCOUNT] -= 2;

		
		header[FDF3SIZE] = fdata[FDF5SIZE];
                header[apodstate(fdata,3)] = fdata[apodstate(fdata,5)];
		header[quadstate(fdata,3)] = fdata[quadstate(fdata,5)];
                header[swstate(fdata,3)] = fdata[swstate(fdata,5)];
                header[obsstate(fdata,3)] = fdata[obsstate(fdata,5)];
                header[origstate(fdata,3)] = fdata[origstate(fdata,5)];
                header[lbl0state(fdata,3)] = fdata[lbl0state(fdata,5)];
                header[lbl1state(fdata,3)] = fdata[lbl1state(fdata,5)];
                header[ftstate(fdata,3)] = fdata[ftstate(fdata,5)];

		header[FDSIZE] = 16;
		header[apodstate(fdata,1)] = 16;
		header[quadstate(fdata,1)] = FD_REAL;
		header[ftstate(fdata,1)] = 0;

		header[FDSPECNUM] = *N_init;
		header[apodstate(fdata,2)] = *N_init;
		header[quadstate(fdata,2)] = FD_REAL;
		header[ftstate(fdata,2)] = 0;

		header[FDF4SIZE] = 1;

		header[FDF5SIZE] = 1;

		header[FDQUADFLAG] = FD_REAL;

		fwrite( header, sizeof( float ), 512, out_fp );
		if ( res_fp ) fwrite( header, sizeof( float ), 512, res_fp );
	}

	fflush( NULL );
}
