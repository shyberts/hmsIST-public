#include "util.h"

#include "args.h"
#include "readheader_util.h"
#include "readheader_pipe2pipe.h"

void	read_pipe2pipe_1D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

if( a->debug ) fprintf( stderr, "Enter read_pipe2pipe_1D_header\n" );

	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 1.0 ) *N_iter *= fdata[FDSPECNUM];
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter *= fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	Param->X_init = fdata[FDSIZE];

	fdata[FDSIZE] = a->X_final;
	fdata[apodstate(fdata,1)] = a->X_final;

	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	*N_init = Param->X_init;
	Param->N_final = Param->X_final;
	Param->ft_end = Param->twoX_final;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

//	if ( a->fft_partial ) fdata[FDSIZE] = 1;
	if ( a->fft_partial ) {
		if ( a->fixX != NO_FIX ) {

			args2param( Param, a );
			ppm2pointX( fdata, a, Param );
		}
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
//	if ( a->fft_partial ) fdata[FDSIZE] = a->X_final;

	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );

// fprintf( stderr, "exit read_pipe2pipe_2D_header!\n" );

	fflush( NULL );
}

void	read_pipe2pipe_2D_header( float *fdata, int* N_init, int* N_iter,  FILE *out_fp,  FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

 fprintf( stderr, "enter read_pipe2pipe_2D_header!\n" );
	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX || fdata[quadstate(fdata,2)] != FD_COMPLEX ) {
		fprintf( stderr, " x & y dimensions have to be complex(%d) (is %d, %d)\n", (int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)], (int) fdata[quadstate(fdata,2)] );
		exit( 2 );
	} 

	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	fprintf( stderr, "%f, %f\n", fdata[FDSIZE], fdata[FDSPECNUM] / 2 );

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;

	fdata[FDSIZE] = a->X_final;
	fdata[FDSPECNUM] = 2*a->Y_final;

	fdata[apodstate(fdata,1)] = a->X_final;
	fdata[apodstate(fdata,2)] = a->Y_final;

	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	*N_init = Param->X_init * Param->Y_init;
	Param->N_final = Param->X_final * Param->Y_final;
	Param->ft_end = Param->twoX_final * Param->twoY_final;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

//	if ( a->fft_partial ) fdata[FDSIZE] = 2;
	if ( a->fft_partial ) {
		if ( a->fixY != NO_FIX ) {

			args2param( Param, a );
			ppm2pointY( fdata, a, Param );

			if ( a->fixX != NO_FIX ) { 
				ppm2pointX( fdata, a, Param );
			}
		}
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
//	if ( a->fft_partial ) fdata[FDSIZE] = a->Y_final;

	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );

// fprintf( stderr, "exit read_pipe2pipe_2D_header!\n" );

	fflush( NULL );
}

void	write_pipe2pipe_2D_header( float *fdata, FILE *out_fp ) {

//	if ( a->fft_partial ) fdata[FDSIZE] = 2;

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );

	fflush( NULL );
}


void	read_pipe2pipe_3D_header( float *fdata, int* N_init, int* N_iter,  FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

if( a->debug ) fprintf( stderr, "Enter read_pipe2pipe_3D_header\n" );

	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX || fdata[quadstate(fdata,2)] != FD_COMPLEX || fdata[quadstate(fdata,3)] != FD_COMPLEX ) {
		fprintf( stderr, " x, y and z dimensions have to be complex(%d) (is %d, %d, %d)\n", (int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)], (int) fdata[quadstate(fdata,2)], (int) fdata[quadstate(fdata,3)] );
		exit( 2 );
	} 

	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;

	fdata[FDSIZE] = a->X_final;
	fdata[FDSPECNUM] = 2*a->Y_final;
	fdata[FDF3SIZE] = 2*a->Z_final;

	fdata[apodstate(fdata,1)] = a->X_final;
	fdata[apodstate(fdata,2)] = a->Y_final;
	fdata[apodstate(fdata,3)] = a->Z_final;

	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	*N_init = Param->X_init * Param->Y_init * Param->Z_init;
	Param->N_final = Param->X_final * Param->Y_final * Param->Z_final;
	Param->ft_end = Param->twoX_final * Param->twoY_final * Param->twoZ_final; 

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( a->fft_partial ) {
		if ( a->fixZ != NO_FIX ) {

			args2param( Param, a );
			ppm2pointZ( fdata, a, Param );

			if ( a->fixY != NO_FIX ) { 
				ppm2pointY( fdata, a, Param );

				if ( a->fixX != NO_FIX ) { 
					ppm2pointX( fdata, a, Param );
				}
			}
		}
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	fflush( NULL );
}

void	read_pipe2pipe_4D_header( float *fdata, int* N_init, int* N_iter,  FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

 fprintf( stderr, "Enter read_pipe2pipe_4D_header\n" );
	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX || fdata[quadstate(fdata,2)] != FD_COMPLEX || fdata[quadstate(fdata,3)] != FD_COMPLEX || fdata[quadstate(fdata,4)] != FD_COMPLEX ) {
		fprintf( stderr, " x, y, z and a dimensions have to be complex(%d) (is %d, %d, %d, %d)\n", (int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)], (int) fdata[quadstate(fdata,2)], (int) fdata[quadstate(fdata,3)], (int) fdata[quadstate(fdata,4)] );
		exit( 2 );
	} 

	*N_iter = 1;

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	Param->T_init = fdata[FDF4SIZE] / 2;

	fdata[FDSIZE] = a->X_final;
	fdata[FDSPECNUM] = 2*a->Y_final;
	fdata[FDF3SIZE] = 2*a->Z_final;
	fdata[FDF4SIZE] = 2*a->T_final;

	fdata[apodstate(fdata,1)] = a->X_final;
	fdata[apodstate(fdata,2)] = a->Y_final;
	fdata[apodstate(fdata,3)] = a->Z_final;
	fdata[apodstate(fdata,4)] = a->T_final;

	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	*N_init = Param->X_init * Param->Y_init * Param->Z_init * Param->T_init;
	Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final;
	Param->ft_end = Param->twoX_final * Param->twoY_final * Param->twoZ_final * Param->twoT_final;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( a->fft_partial ) {
		if ( a->fixT != NO_FIX ) {

			args2param( Param, a );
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

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	fflush( NULL );
	
}

void	read_pipe2pipe_5D_header( float *fdata, int* N_init, int* N_iter,  FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

 fprintf( stderr, "Enter read_pipe2pipe_5D_header\n" );
	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,2)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,3)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,4)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,5)] != FD_COMPLEX ) {
		fprintf( stderr, " x, y, z and a dimensions have to be complex(%d) (is %d, %d, %d, %d)\n", (int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)], (int) fdata[quadstate(fdata,2)], (int) fdata[quadstate(fdata,3)], (int) fdata[quadstate(fdata,4)] );
		exit( 2 );
	} 

	*N_iter = 1;

 fprintf( stderr, "Getting init\n" );
	 fprintf(stderr, " Param->X_final : %d\n", Param->X_final);
         fprintf(stderr, " Param->Y_final : %d\n", Param->Y_final);
         fprintf(stderr, " Param->Z_final : %d\n", Param->Z_final);
         fprintf(stderr, " Param->T_final : %d\n", Param->T_final);
         fprintf(stderr, " Param->U_final : %d\n", Param->U_final);

	Param->X_init = (int) fdata[FDSIZE];
	Param->Y_init = (int) fdata[FDSPECNUM] / 2;
	Param->Z_init = (int) fdata[FDF3SIZE] / 2;
	Param->T_init = (int) fdata[FDF4SIZE] / 2;
	Param->U_init = (int) fdata[FDF5SIZE] / 2;

	 fprintf(stderr, " Param->twoX_final : %ld\n", Param->twoX_final);
         fprintf(stderr, " Param->twoY_final : %ld\n", Param->twoY_final);
         fprintf(stderr, " Param->twoZ_final : %ld\n", Param->twoZ_final);
         fprintf(stderr, " Param->twoT_final : %ld\n", Param->twoT_final);
         fprintf(stderr, " Param->twoU_final : %ld\n", Param->twoU_final);


	 fprintf(stderr, " Param->X_init : %d\n", Param->X_init);
         fprintf(stderr, " Param->Y_init : %d\n", Param->Y_init);
         fprintf(stderr, " Param->Z_init : %d\n", Param->Z_init);
         fprintf(stderr, " Param->T_init : %d\n", Param->T_init);
         fprintf(stderr, " Param->U_init : %d\n", Param->U_init);
	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	*N_init = Param->X_init * Param->Y_init * Param->Z_init * Param->T_init * Param->U_init;
	Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final * Param->U_final;
	Param->ft_end = Param->twoX_final * Param->twoY_final * Param->twoZ_final * Param->twoT_final * Param->twoU_final;

 fprintf( stderr, "Getting order %d\n", Param->order );
		int 	ord[5];
		int 	rem[5];

		ord[1] = Param->order / 10000 ; rem[1] = Param->order % 10000 ;
 fprintf( stderr, "ord{1] = %d, rem[1] = %d  \n", ord[1],rem[1] );
		ord[2] = rem[1] / 1000; rem[2] = rem[1] % 1000;
 fprintf( stderr, "ord{2] = %d, rem[2] = %d  \n", ord[2],rem[2] );
		ord[3] = rem[2] / 100;  rem[3] = rem[2] % 100;
 fprintf( stderr, "ord{3] = %d, rem[3] = %d  \n", ord[3],rem[3] );
		ord[4] = rem[3] / 10;   ord[5] = rem[3] % 10;
 fprintf( stderr, "ord{4] = %d, ord[5] = %d  \n", ord[4],ord[5] );

		switch (ord[1] ) {
			case 1 : fdata[FDSIZE] = Param->X_final; fprintf(stderr,"1\n"); fdata[apodstate(fdata,1)] = Param->X_final; break;
			case 2 : fdata[FDSIZE] = Param->Y_final; fprintf(stderr,"2\n"); fdata[apodstate(fdata,1)] = Param->Y_final; break;
			case 3 : fdata[FDSIZE] = Param->Z_final; fprintf(stderr,"3\n"); fdata[apodstate(fdata,1)] = Param->Z_final; break;
			case 4 : fdata[FDSIZE] = Param->T_final; fprintf(stderr,"4\n"); fdata[apodstate(fdata,1)] = Param->T_final; break;
			case 5 : fdata[FDSIZE] = Param->U_final; fprintf(stderr,"5\n"); fdata[apodstate(fdata,1)] = Param->U_final; break;
			default: fprintf( stderr, "ord{1] = %d, exit=(-2) \n", ord[1] ); exit(-2);
		}
	 fprintf(stderr, " fdata[FDSIZE] : %d\n", (int) fdata[FDSIZE]);
		switch (ord[2] ) {
			case 1 : fdata[FDSPECNUM] = 2*Param->X_final; fdata[apodstate(fdata,2)] = Param->X_final; break;
			case 2 : fdata[FDSPECNUM] = 2*Param->Y_final; fdata[apodstate(fdata,2)] = Param->Y_final; break;
			case 3 : fdata[FDSPECNUM] = 2*Param->Z_final; fdata[apodstate(fdata,2)] = Param->Z_final; break;
			case 4 : fdata[FDSPECNUM] = 2*Param->T_final; fdata[apodstate(fdata,2)] = Param->T_final; break;
			case 5 : fdata[FDSPECNUM] = 2*Param->U_final; fdata[apodstate(fdata,2)] = Param->U_final; break;
			default: fprintf( stderr, "ord{2] = %d, exit=(-2) \n", ord[2] ); exit(-2);
		}
		switch (ord[3] ) {
			case 1 : fdata[FDF3SIZE] = 2*Param->X_final; fdata[apodstate(fdata,3)] = Param->X_final; break;
			case 2 : fdata[FDF3SIZE] = 2*Param->Y_final; fdata[apodstate(fdata,3)] = Param->Y_final; break;
			case 3 : fdata[FDF3SIZE] = 2*Param->Z_final; fdata[apodstate(fdata,3)] = Param->Z_final; break;
			case 4 : fdata[FDF3SIZE] = 2*Param->T_final; fdata[apodstate(fdata,3)] = Param->T_final; break;
			case 5 : fdata[FDF3SIZE] = 2*Param->U_final; fdata[apodstate(fdata,3)] = Param->U_final; break;
			default: fprintf( stderr, "ord{3] = %d, exit=(-2) \n", ord[3] ); exit(-2);
		}
		switch (ord[4] ) {
			case 1 : fdata[FDF4SIZE] = 2*Param->X_final; fdata[apodstate(fdata,4)] = Param->X_final; break;
			case 2 : fdata[FDF4SIZE] = 2*Param->Y_final; fdata[apodstate(fdata,4)] = Param->Y_final; break;
			case 3 : fdata[FDF4SIZE] = 2*Param->Z_final; fdata[apodstate(fdata,4)] = Param->Z_final; break;
			case 4 : fdata[FDF4SIZE] = 2*Param->T_final; fdata[apodstate(fdata,4)] = Param->T_final; break;
			case 5 : fdata[FDF4SIZE] = 2*Param->U_final; fdata[apodstate(fdata,4)] = Param->U_final; break;
			default: fprintf( stderr, "ord{4] = %d, exit=(-2) \n", ord[4] ); exit(-2);
		}
		switch (ord[5] ) {
			case 1 : fdata[FDF5SIZE] = 2*Param->X_final; fdata[apodstate(fdata,5)] = Param->X_final; break;
			case 2 : fdata[FDF5SIZE] = 2*Param->Y_final; fdata[apodstate(fdata,5)] = Param->Y_final; break;
			case 3 : fdata[FDF5SIZE] = 2*Param->Z_final; fdata[apodstate(fdata,5)] = Param->Z_final; break;
			case 4 : fdata[FDF5SIZE] = 2*Param->T_final; fdata[apodstate(fdata,5)] = Param->T_final; break;
			case 5 : fdata[FDF5SIZE] = 2*Param->U_final; fdata[apodstate(fdata,5)] = Param->U_final; break;
			default: fprintf( stderr, "ord{5] = %d, exit=(-2) \n", ord[5] ); exit(-2);
		}

 fprintf( stderr, "%f %f %f %f %f\n", fdata[FDSIZE], fdata[FDSPECNUM], fdata[FDF3SIZE], fdata[FDF4SIZE], fdata[FDF5SIZE]);

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( a->fft_partial ) {
		if ( a->fixT != NO_FIX ) {

			args2param( Param, a );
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

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	fflush( NULL );
 	fprintf( stderr, "Exiting read_pipe2pipe_5D_header\n" );
	
}

void	read_pipe2pipe_direct_2D_header( float *fdata, int* N_init, int* N_iter,  FILE *out_fp,  FILE *res_fp, FILE *deb_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

if( a->debug ) fprintf( stderr, "Enter read_pipe2pipe_direct_2D_header\n" );
	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,2)] != FD_COMPLEX ) {
		fprintf( stderr, " x & y dimensions have to be complex(%d) (are %d, %d)\n",
				(int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)],
				(int) fdata[quadstate(fdata,2)] );
		exit( 2 );
	} 

	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 2.0 ) *N_iter = fdata[FDF3SIZE];
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter *= fdata[FDF4SIZE];

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	*N_init = Param->X_init * Param->Y_init;
	fdata[FDSIZE] = a->X_final;
	fdata[FDSPECNUM] = 2*a->Y_final;
	fdata[apodstate(fdata,1)] = a->X_final;
	fdata[apodstate(fdata,2)] = a->Y_final;

//	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	if ( deb_fp ) fwrite( fdata, sizeof( float ), 512, deb_fp );

	fflush( NULL );
}

void	read_pipe2pipe_direct_3D_header( float *fdata, int* N_init, int* N_iter,  FILE *out_fp,  FILE *res_fp, FILE *deb_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {
if( a->debug ) fprintf( stderr, "Enter read_pipe2pipe_direct_3D_header\n" );
	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,2)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,3)] != FD_COMPLEX ) {
		fprintf( stderr, " x, y & z dimensions have all to be complex(%d) (are %d, %d, %d)\n",
				(int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)],
				(int) fdata[quadstate(fdata,2)],
				(int) fdata[quadstate(fdata,3)] );
		exit( 2 );
	} 

	*N_iter = 1;
	if ( fdata[FDDIMCOUNT] > 3.0 ) *N_iter = fdata[FDF4SIZE];

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	*N_init = Param->X_init * Param->Y_init * Param->Z_init;
	fdata[FDSIZE] = a->X_final;
	fdata[FDSPECNUM] = 2*a->Y_final;
	fdata[FDF3SIZE] = 2*a->Z_final;
	fdata[apodstate(fdata,1)] = a->X_final;
	fdata[apodstate(fdata,2)] = a->Y_final;
	fdata[apodstate(fdata,3)] = a->Z_final;

//	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	if ( deb_fp ) fwrite( fdata, sizeof( float ), 512, deb_fp );

	fflush( NULL );
}

void	read_pipe2pipe_direct_4D_header( float *fdata, int* N_init, int* N_iter,  FILE *out_fp,  FILE *res_fp, FILE *deb_fp, param_t *Param, const arg_t *a, sampling_t *Sampling ) {

if( a->debug ) fprintf( stderr, "Enter read_pipe2pipe_direct_4D_header\n" );
	if ( fdata[quadstate(fdata,1)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,2)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,3)] != FD_COMPLEX ||
	     fdata[quadstate(fdata,4)] != FD_COMPLEX ) {
		fprintf( stderr, " x, y, z & t dimensions have all to be complex(%d) (are %d, %d, %d, %d)\n",
				(int) FD_COMPLEX, 
				(int) fdata[quadstate(fdata,1)],
				(int) fdata[quadstate(fdata,2)],
				(int) fdata[quadstate(fdata,3)],
				(int) fdata[quadstate(fdata,4)] );
		exit( 2 );
	} 

	*N_iter = 1;

	Param->X_init = fdata[FDSIZE];
	Param->Y_init = fdata[FDSPECNUM] / 2;
	Param->Z_init = fdata[FDF3SIZE] / 2;
	Param->T_init = fdata[FDF4SIZE] / 2;
	*N_init = Param->X_init * Param->Y_init * Param->Z_init * Param->T_init;
	fdata[FDSIZE] = a->X_final;
	fdata[FDSPECNUM] = 2*a->Y_final;
	fdata[FDF3SIZE] = 2*a->Z_final;
	fdata[FDF4SIZE] = 2*a->T_final;
	fdata[apodstate(fdata,1)] = a->X_final;
	fdata[apodstate(fdata,2)] = a->Y_final;
	fdata[apodstate(fdata,3)] = a->Z_final;
	fdata[apodstate(fdata,4)] = a->T_final;

//	if ( Sampling ) fdata[FDSIZE] = Sampling->obtained.n;

	if (a->user ) {
		fdata[FDUSER1] = 0xfe;
		fdata[FDUSER2] = a->dim;
		fdata[FDUSER3] = a->X_final;
		fdata[FDUSER4] = a->Y_final;
		fdata[FDUSER5] = a->Z_final;
	}

	if ( out_fp ) fwrite( fdata, sizeof( float ), 512, out_fp );
	if ( res_fp ) fwrite( fdata, sizeof( float ), 512, res_fp );
	if ( deb_fp ) fwrite( fdata, sizeof( float ), 512, deb_fp );

	fflush( NULL );
}
