#include "util.h"
#include "fft_util.h"
#include "fft_partialIII.h"

void	fft_execute_fixIII( fftw_complex* fftw_in, fftw_complex* fftw_out, int fixI, int sign, int I_final, int twoI_final, int dimension )
{
	int	w, i;

	if ( sign == FFTW_FORWARD ) {

		static int	has_initF[3] = { 0, 0, 0 };

		double* cos_table[3] = { NULL, NULL, NULL };
		double* sin_table[3] = { NULL, NULL, NULL };

//		cos_table = (double*) malloc( twoI_final * sizeof(double) );
//		sin_table = (double*) malloc( twoI_final * sizeof(double) );

		static  double* XcosF[3] = { NULL, NULL, NULL };
		static	double*	XsinF[3] = { NULL, NULL, NULL };

		static  double* YcosF[3] = { NULL, NULL, NULL };
		static	double*	YsinF[3] = { NULL, NULL, NULL };

		static  double* ZcosF[3] = { NULL, NULL, NULL };
		static	double*	ZsinF[3] = { NULL, NULL, NULL };

		static  double* TcosF[3] = { NULL, NULL, NULL };
		static	double*	TsinF[3] = { NULL, NULL, NULL };

		for ( w = 0 ; w < 3 ; w++ ) switch ( dimension ) {
			case 1 : {
				if ( !XcosF[w] ) has_initF[w] = 0;
				if ( !XcosF[w] ) XcosF[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !XsinF[w] ) XsinF[w] = (double*) malloc( twoI_final * sizeof(double) );
					cos_table[w] = XcosF[w]; sin_table[w] = XsinF[w];
			} break;
			case 2 : {
				if ( !YcosF[w] ) has_initF[w] = 0;
				if ( !YcosF[w] ) YcosF[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !YsinF[w] ) YsinF[w] = (double*) malloc( twoI_final * sizeof(double) );
					cos_table[w] = YcosF[w]; sin_table[w] = YsinF[w];
			} break;
			case 3 : {
				if ( !ZcosF[w] ) has_initF[w] = 0;
				if ( !ZcosF[w] ) ZcosF[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !ZsinF[w] ) ZsinF[w] = (double*) malloc( twoI_final * sizeof(double) );
					cos_table[w] = ZcosF[w]; sin_table[w] = ZsinF[w];
			} break;
			case 4 : {
				if ( !TcosF[w] ) has_initF[w] = 0;
				if ( !TcosF[w] ) TcosF[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !TsinF[w] ) TsinF[w] = (double*) malloc( twoI_final * sizeof(double) );
					cos_table[w] = TcosF[w]; sin_table[w] = TsinF[w];
			} break;
			default : {
				fprintf( stderr, "Unknown case fftw__execute_fixI Forward\n");
				exit ( 1 );
			} break;
		}

		for ( w = 0 ; w < 3 ; w++ ) if ( !has_initF[w] ) {
			int	I = ( fixI + w - 1 + twoI_final ) % twoI_final;
 			double	c = 2.0 * 3.1415926535 * I / ( twoI_final );

			for ( i = 0 ; i < twoI_final ; i++ ) {
				double	ci = c*i;
				cos_table[w][i] = cos( ci );
				sin_table[w][i] = sin( ci );
			}
			has_initF[w]= 1;
		}


		for ( i = 0 ; i < twoI_final ; i++ ) {
	
			fftw_out[i][0] = 0.0;
			fftw_out[i][1] = 0.0;
		}


		for ( w = 0 ; w < 3 ; w++ ) for ( i = 0 ; i < twoI_final ; i++ ) {
			double	c_ci = cos_table[w][i];
			double	s_ci = sin_table[w][i];
	
			int	I = ( w - 1 + twoI_final ) % twoI_final;

			fftw_out[I][0] += fftw_in[i][0]*c_ci + fftw_in[i][1]*s_ci ;
			fftw_out[I][1] += fftw_in[i][0]*s_ci - fftw_in[i][1]*c_ci ;
		}

	}
	else if ( sign == FFTW_BACKWARD ) {

		double	a = ( 3.1415926535 / 2.0 ) / ( twoI_final );

		static	int	has_initB[3] = { 0, 0, 0 };

		double* cos_table[3] = { NULL, NULL, NULL };
		double* sin_table[3] = { NULL, NULL, NULL };
		double* apod_table = NULL;

		static  double* XcosB[3] = { NULL, NULL, NULL };
		static	double*	XsinB[3] = { NULL, NULL, NULL };
		static	double*	Xapod = NULL;

		static  double* YcosB[3] = { NULL, NULL, NULL };
		static	double*	YsinB[3] = { NULL, NULL, NULL };
		static	double*	Yapod = NULL;

		static  double* ZcosB[3] = { NULL, NULL, NULL };
		static	double*	ZsinB[3] = { NULL, NULL, NULL };
		static	double*	Zapod = NULL;

		static  double* TcosB[3] = { NULL, NULL, NULL };
		static	double*	TsinB[3] = { NULL, NULL, NULL };
		static	double*	Tapod = NULL;

		for ( w = 0 ; w < 3 ; w++ ) switch ( dimension ) {
			case 1 : {
				if ( !XcosB[w] ) has_initB[w] = 0;
				if ( !XcosB[w] ) XcosB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !XsinB[w] ) XsinB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Xapod ) Xapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table[w] = XcosB[w]; sin_table[w] = XsinB[w]; apod_table = Xapod;
			} break;
			case 2 : {
				if ( !YcosB[w] ) has_initB[w] = 0;
				if ( !YcosB[w] ) YcosB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !YsinB[w] ) YsinB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Yapod ) Yapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table[w] = YcosB[w]; sin_table[w] = YsinB[w]; apod_table = Yapod;
			} break;
			case 3 : {
				if ( !ZcosB[w] ) has_initB[w] = 0;
				if ( !ZcosB[w] ) ZcosB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !ZsinB[w] ) ZsinB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Zapod ) Zapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table[w] = ZcosB[w]; sin_table[w] = ZsinB[w]; apod_table = Zapod;
			} break;
			case 4 : {
				if ( !TcosB[w] ) has_initB[w] = 0;
				if ( !TcosB[w] ) TcosB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !TsinB[w] ) TsinB[w] = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Tapod ) Tapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table[w] = TcosB[w]; sin_table[w] = TsinB[w]; apod_table = Tapod;
			} break;
			default : {
				fprintf( stderr, "Unknown case fftw__execute_fixI Backward\n");
				exit ( 1 );
			} break;
		}

		for ( w = 0 ; w < 3 ; w++ ) if ( !has_initB[w] ) {
			for ( i = 0 ; i < twoI_final ; i++ ) {
				int	I = ( fixI + w - 1 + twoI_final ) % twoI_final;
				double	c = 2.0 * 3.1415926535 * I / ( twoI_final );
				double	ci = c*i;
				cos_table[w][i] = cos( ci );
				sin_table[w][i] = sin( ci );
				apod_table[i] = cos( a*i );
			}
			has_initB[w] = 1;
		}

		for ( i = 0 ; i < twoI_final ; i++ ) {
	
			fftw_out[i][0] = 0.0;
			fftw_out[i][1] = 0.0;
		}

		for ( w = 0 ; w < 3 ; w++ ) for ( i = 0 ; i < twoI_final ; i++ ) {
			double	c_ci = cos_table[w][i];
			double	s_ci = sin_table[w][i];
			double	c_ai = apod_table[i];
			int	I = ( w - 1 + twoI_final ) % twoI_final;
			fftw_out[i][0] += c_ai * (fftw_in[I][0]*c_ci + fftw_in[I][1]*s_ci);
			fftw_out[i][1] += c_ai * (fftw_in[I][0]*s_ci - fftw_in[I][1]*c_ci);
		}

	}
}

void	fftw_1D_fixIII_X( fftw_complex* fftw_1D_in, fftw_complex* fftw_1D_fft, int fixX, int sign, param_t *p )
{
	static	fftw_complex	*fftw_x_in = NULL;
	static	fftw_complex	*fftw_x_out = NULL;

	int 	i, x;
	int	c = 0;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
//	fprintf( stderr, "At sign == FFTW_FORWARD\n");

	if ( sign == FFTW_FORWARD) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, p );
			fftw_x_in[x][0] = fftw_1D_in[c][0];
			fftw_x_in[x][1] = fftw_1D_in[c][1];
			fftw_1D_fft[c][0] = 0.0;
			fftw_1D_fft[c][1] = 0.0;
		}

		fft_execute_fixIII( fftw_x_in, fftw_x_out, fixX, sign, p->X_final, p->twoX_final, 1 );
		for ( i = 0 ; i < 3 ; i++ ) {
			int	I = ( i - 1 + twoI_final ) % twoI_final;
			c = coord2( 0, 0, 0, I, p );
			fftw_1D_fft[c][0] = fftw_x_out[I][0] / X_norm;
			fftw_1D_fft[c][1] = fftw_x_out[I][1] / X_norm;
		}

	}
	else if ( sign == FFTW_BACKWARD ) {
		copy_1D( fftw_1D_in, fftw_1D_fft, p );
	}	

//	fprintf( stderr, "At sign == FFTW_BACKWARD\n");

	if ( sign == FFTW_BACKWARD) {

		for ( i = 0 ; i < 3 ; i++ ) {
			int	I = ( i - 1 + twoI_final ) % twoI_final;
			c = coord2( 0, 0, 0, I, p );
			fftw_x_in[I][0] = fftw_1D_fft[c][0];
			fftw_x_in[I][1] = fftw_1D_fft[c][1];

		fft_execute_fixIII( fftw_x_in, fftw_x_out, fixX, sign, p->Y_final, p->twoX_final, 1 );

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, p );
			fftw_1D_fft[c][0] = fftw_x_out[x][0] / X_norm;
			fftw_1D_fft[c][1] = fftw_x_out[x][1] / X_norm;
		}
	}

//	fprintf( stderr, "At fftw_1D_fixX exit\n");

}

void	fftw_2D_fixIII_Y( fftw_quart* fftw_2D_in, fftw_quart* fftw_2D_fft, int fixY, int sign, param_t *p )
{
	static	fftw_complex	*fftw_x_in = NULL;
	static	fftw_complex	*fftw_x_out = NULL;
	static	fftw_complex	*fftw_y_in = NULL;
	static	fftw_complex	*fftw_y_out = NULL;

	static	fftw_plan	forw_oneD_x_plan = NULL;
	static	fftw_plan	forw_oneD_y_plan = NULL;

	static	fftw_plan	back_oneD_x_plan = NULL;
	static	fftw_plan	back_oneD_y_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( p->twoY_final ) : 1.0;

	int 	x, y;
	int	c = 0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	copy_2D( fftw_2D_in, fftw_2D_fft, p );

	if ( sign == FFTW_FORWARD) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, p );
				fftw_y_in[y][0] = fftw_2D_fft[c][0][0];
				fftw_y_in[y][1] = fftw_2D_fft[c][1][0];
			}

			fft_execute_fixIII( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

			c = coord2( 0, 0, 0, x, p );
			fftw_2D_fft[c][0][0] = fftw_y_out[0][0] / Y_norm;
			fftw_2D_fft[c][1][0] = fftw_y_out[0][1] / Y_norm;

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, p );
				fftw_y_in[y][0] = fftw_2D_fft[c][0][1];
				fftw_y_in[y][1] = fftw_2D_fft[c][1][1];
			}

			fft_execute_fixIII( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

			c = coord2( 0, 0, 0, x, p );
			fftw_2D_fft[c][0][1] = fftw_y_out[0][0] / Y_norm;
			fftw_2D_fft[c][1][1] = fftw_y_out[0][1] / Y_norm;

		}
	}

	for ( x = 0 ; x < p->twoX_final; x++ ) {
		c = coord2( 0, 0, 0, x, p );
		fftw_x_in[x][0] = fftw_2D_fft[c][0][0];
		fftw_x_in[x][1] = fftw_2D_fft[c][0][1];
	}

	if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
	if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

	for ( x = 0 ; x < p->twoX_final; x++ ) {
		c = coord2( 0, 0, 0, x, p );
		fftw_2D_fft[c][0][0] = fftw_x_out[x][0] / X_norm;
		fftw_2D_fft[c][0][1] = fftw_x_out[x][1] / X_norm;
		fftw_x_in[x][0] = fftw_2D_fft[c][1][0];
		fftw_x_in[x][1] = fftw_2D_fft[c][1][1];
	}

	if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
	if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

	for ( x = 0 ; x < p->twoX_final; x++ ) {
		c = coord2( 0, 0, 0, x, p );
		fftw_2D_fft[c][1][0] = fftw_x_out[x][0] / X_norm;
		fftw_2D_fft[c][1][1] = fftw_x_out[x][1] / X_norm;
	}

	if ( sign == FFTW_BACKWARD) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {

			c = coord2( 0, 0, 0, x, p );
			fftw_y_in[0][0] = fftw_2D_fft[c][0][0];
			fftw_y_in[0][1] = fftw_2D_fft[c][1][0];

			fft_execute_fixIII( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, p );
				fftw_2D_fft[c][0][0] = fftw_y_out[y][0] / Y_norm;
				fftw_2D_fft[c][1][0] = fftw_y_out[y][1] / Y_norm;
			}

			c = coord2( 0, 0, 0, x, p );
			fftw_y_in[0][0] = fftw_2D_fft[c][0][1];
			fftw_y_in[0][1] = fftw_2D_fft[c][1][1];

			fft_execute_fixIII( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, p );
				fftw_2D_fft[c][0][1] = fftw_y_out[y][0] / Y_norm;
				fftw_2D_fft[c][1][1] = fftw_y_out[y][1] / Y_norm;
			}

		}
	}
}

void	fftw_3D_fixIII_Z( fftw_oct* fftw_3D_in, fftw_oct* fftw_3D_fft, int fixZ, int sign, param_t *p )
{
	static	fftw_complex	*fftw_x_in = NULL;
	static	fftw_complex	*fftw_x_out = NULL;
	static	fftw_complex	*fftw_y_in = NULL;
	static	fftw_complex	*fftw_y_out = NULL;
	static	fftw_complex	*fftw_z_in = NULL;
	static	fftw_complex	*fftw_z_out = NULL;

	static	fftw_plan	forw_oneD_x_plan = NULL;
	static	fftw_plan	forw_oneD_y_plan = NULL;
	static	fftw_plan	forw_oneD_z_plan = NULL;

	static	fftw_plan	back_oneD_x_plan = NULL;
	static	fftw_plan	back_oneD_y_plan = NULL;
	static	fftw_plan	back_oneD_z_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( p->twoY_final ) : 1.0;
	double	Z_norm = (sign == FFTW_BACKWARD) ? ( p->twoZ_final ) : 1.0;

	int 	x, y, z;
	int	c = 0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_z_in  = (fftw_complex*) malloc( p->twoZ_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_z_out = (fftw_complex*) malloc( p->twoZ_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_y_plan ) forw_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_FORWARD, FFTW_ESTIMATE );

	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	copy_3D( fftw_3D_in, fftw_3D_fft, p );

	if ( sign == FFTW_FORWARD) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_z_in[z][0] = fftw_3D_fft[c][0][0][0];
					fftw_z_in[z][1] = fftw_3D_fft[c][1][0][0];
				}

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				c = coord2( 0, 0, y, x, p );
				fftw_3D_fft[c][0][0][0] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][0][0] = fftw_z_out[0][1] / Z_norm;

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_z_in[z][0] = fftw_3D_fft[c][0][0][1];
					fftw_z_in[z][1] = fftw_3D_fft[c][1][0][1];
				}

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				c = coord2( 0, 0, y, x, p );
				fftw_3D_fft[c][0][0][1] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][0][1] = fftw_z_out[0][1] / Z_norm;

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_z_in[z][0] = fftw_3D_fft[c][0][1][0];
					fftw_z_in[z][1] = fftw_3D_fft[c][1][1][0];
				}

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				c = coord2( 0, 0, y, x, p );
				fftw_3D_fft[c][0][1][0] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][1][0] = fftw_z_out[0][1] / Z_norm;

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_z_in[z][0] = fftw_3D_fft[c][0][1][1];
					fftw_z_in[z][1] = fftw_3D_fft[c][1][1][1];
				}

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				c = coord2( 0, 0, y, x, p );
				fftw_3D_fft[c][0][1][1] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][1][1] = fftw_z_out[0][1] / Z_norm;
			}
		}
	}

	for ( y = 0 ; y < p->twoY_final; y++ ) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_x_in[x][0] = fftw_3D_fft[c][0][0][0];
			fftw_x_in[x][1] = fftw_3D_fft[c][0][0][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][0][0][0] = fftw_x_out[x][0] / X_norm;
			fftw_3D_fft[c][0][0][1] = fftw_x_out[x][1] / X_norm;
			fftw_x_in[x][0] = fftw_3D_fft[c][0][1][0];
			fftw_x_in[x][1] = fftw_3D_fft[c][0][1][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][0][1][0] = fftw_x_out[x][0] / X_norm;
			fftw_3D_fft[c][0][1][1] = fftw_x_out[x][1] / X_norm;
			fftw_x_in[x][0] = fftw_3D_fft[c][1][0][0];
			fftw_x_in[x][1] = fftw_3D_fft[c][1][0][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][1][0][0] = fftw_x_out[x][0] / X_norm;
			fftw_3D_fft[c][1][0][1] = fftw_x_out[x][1] / X_norm;
			fftw_x_in[x][0] = fftw_3D_fft[c][1][1][0];
			fftw_x_in[x][1] = fftw_3D_fft[c][1][1][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][1][1][0] = fftw_x_out[x][0] / X_norm;
			fftw_3D_fft[c][1][1][1] = fftw_x_out[x][1] / X_norm;
		}
	}

	for ( x = 0 ; x < p->twoX_final; x++ ) {
		for ( y = 0 ; y < p->twoY_final; y++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_y_in[y][0] = fftw_3D_fft[c][0][0][0];
			fftw_y_in[y][1] = fftw_3D_fft[c][0][1][0];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

		for ( y = 0 ; y < p->twoY_final; y++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][0][0][0] = fftw_y_out[y][0] / Y_norm;
			fftw_3D_fft[c][0][1][0] = fftw_y_out[y][1] / Y_norm;
			fftw_y_in[y][0] = fftw_3D_fft[c][0][0][1];
			fftw_y_in[y][1] = fftw_3D_fft[c][0][1][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

		for ( y = 0 ; y < p->twoY_final; y++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][0][0][1] = fftw_y_out[y][0] / Y_norm;
			fftw_3D_fft[c][0][1][1] = fftw_y_out[y][1] / Y_norm;
			fftw_y_in[y][0] = fftw_3D_fft[c][1][0][0];
			fftw_y_in[y][1] = fftw_3D_fft[c][1][1][0];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

		for ( y = 0 ; y < p->twoY_final; y++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][1][0][0] = fftw_y_out[y][0] / Y_norm;
			fftw_3D_fft[c][1][1][0] = fftw_y_out[y][1] / Y_norm;
			fftw_y_in[y][0] = fftw_3D_fft[c][1][0][1];
			fftw_y_in[y][1] = fftw_3D_fft[c][1][1][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

		for ( y = 0 ; y < p->twoY_final; y++ ) {
			c = coord2( 0, 0, y, x, p );
			fftw_3D_fft[c][1][0][1] = fftw_y_out[y][0] / Y_norm;
			fftw_3D_fft[c][1][1][1] = fftw_y_out[y][1] / Y_norm;
		}
	}

	if ( sign == FFTW_BACKWARD) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {

				c = coord2( 0, 0, y, x, p );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][0][0];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][0][0];

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[c][0][0][0] = fftw_z_out[z][0] / Z_norm;
					fftw_3D_fft[c][1][0][0] = fftw_z_out[z][1] / Z_norm;
				}

				c = coord2( 0, 0, y, x, p );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][0][1];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][0][1];

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[c][0][0][1] = fftw_z_out[z][0] / Z_norm;
					fftw_3D_fft[c][1][0][1] = fftw_z_out[z][1] / Z_norm;
				}

				c = coord2( 0, 0, y, x, p );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][1][0];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][1][0];

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[c][0][1][0] = fftw_z_out[z][0] / Z_norm;
					fftw_3D_fft[c][1][1][0] = fftw_z_out[z][1] / Z_norm;
				}

				c = coord2( 0, 0, y, x, p );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][1][1];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][1][1];

				fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[z][0][1][1] = fftw_z_out[0][0] / Z_norm;
					fftw_3D_fft[z][1][1][1] = fftw_z_out[0][1] / Z_norm;
				}
			}
		}
	}
}

void	fftw_4D_fixIII_ZT( fftw_hex* fftw_4D_in, fftw_hex* fftw_4D_fft, int fixZ, int fixT, int sign, param_t *Param )
{
	static	fftw_complex	*fftw_x_in = NULL;
	static	fftw_complex	*fftw_x_out = NULL;
	static	fftw_complex	*fftw_y_in = NULL;
	static	fftw_complex	*fftw_y_out = NULL;
	static	fftw_complex	*fftw_z_in = NULL;
	static	fftw_complex	*fftw_z_out = NULL;
	static	fftw_complex	*fftw_t_in = NULL;
	static	fftw_complex	*fftw_t_out = NULL;

	static	fftw_plan	forw_oneD_x_plan = NULL;
	static	fftw_plan	forw_oneD_y_plan = NULL;

	static	fftw_plan	back_oneD_x_plan = NULL;
	static	fftw_plan	back_oneD_y_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( Param->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( Param->twoY_final ) : 1.0;
	double	Z_norm = (sign == FFTW_BACKWARD) ? ( Param->twoZ_final ) : 1.0;
	double	T_norm = (sign == FFTW_BACKWARD) ? ( Param->twoT_final ) : 1.0;

	int 	x, y, z, t;
	int 	p, q, r, s;
	int	c = 0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( Param->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( Param->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_z_in ) fftw_z_in  = (fftw_complex*) malloc( Param->twoZ_final * sizeof( fftw_complex ) );
	if ( !fftw_z_out) fftw_z_out = (fftw_complex*) malloc( Param->twoZ_final * sizeof( fftw_complex ) );
	if ( !fftw_t_in ) fftw_t_in  = (fftw_complex*) malloc( Param->twoT_final * sizeof( fftw_complex ) );
	if ( !fftw_t_out) fftw_t_out = (fftw_complex*) malloc( Param->twoT_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( Param->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_y_plan ) forw_oneD_y_plan = fftw_plan_dft_1d( Param->twoY_final, fftw_y_in, fftw_y_out, FFTW_FORWARD, FFTW_ESTIMATE );

	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( Param->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( Param->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	copy_4D( fftw_4D_in, fftw_4D_fft, Param );

	if ( sign == FFTW_FORWARD) {
		for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {
			for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {
				for ( z = 0 ; z < Param->twoZ_final; z++ ) for ( r = 0 ; r < 2 ; r++ ) {

					for ( t = 0 ; t < Param->twoT_final; t++ ) {
						c = coord2( t, z, y, x, Param );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][r][q][p];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][r][q][p];
					}

					fft_execute_fixIII( fftw_t_in, fftw_t_out, fixT, sign, Param->T_final, Param->twoT_final, 4 );

					c = coord2( 0, z, y, x, Param );
					fftw_4D_fft[c][0][r][q][p] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][r][q][p] = fftw_t_out[0][1] / T_norm;
				}

//				for ( t = 0 ; t < Param->twoT_final; t++ ) for ( s = 0 ; s < 2 ; s++ ) {

					for ( z = 0 ; z < Param->twoZ_final; z++ ) {
						c = coord2( 0, z, y, x, Param );
						fftw_z_in[z][0] = fftw_4D_fft[c][s][0][q][p];
						fftw_z_in[z][1] = fftw_4D_fft[c][s][1][q][p];
					}

					fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, Param->Z_final, Param->twoZ_final, 3 );

					c = coord2( 0, 0, y, x, Param );
					fftw_4D_fft[c][s][0][q][p] = fftw_z_out[0][0] / Z_norm;
					fftw_4D_fft[c][s][1][q][p] = fftw_z_out[0][1] / Z_norm;
//				}
			}
		}
	}

	for ( t = 0 ; t < Param->twoY_final; t++ ) for ( s = 0 ; s < 2 ; s++ ) {
		for ( z = 0 ; z < Param->twoZ_final; z++ ) for ( r = 0 ; r < 2 ; r++ ) {
			for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {

				for ( x = 0 ; x < Param->twoX_final; x++ ) {
					c = coord2( t, z, y, x, Param );
					fftw_x_in[x][0] = fftw_4D_fft[c][s][r][q][0];
					fftw_x_in[x][1] = fftw_4D_fft[c][s][r][q][1];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

				for ( x = 0 ; x < Param->twoX_final; x++ ) {
					c = coord2( t, z, y, x, Param );
					fftw_4D_fft[c][s][r][q][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][s][r][q][1] = fftw_x_out[x][1] / X_norm;
				}
			}

			for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {

				for ( y = 0 ; y < Param->twoY_final; y++ ) {
					c = coord2( t, z, y, x, Param );
					fftw_y_in[y][0] = fftw_4D_fft[c][s][r][0][p];
					fftw_y_in[y][1] = fftw_4D_fft[c][s][r][1][p];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

				for ( y = 0 ; y < Param->twoY_final; y++ ) {
					c = coord2( t, z, y, x, Param );
					fftw_4D_fft[c][s][r][0][p] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][s][r][1][p] = fftw_y_out[y][1] / Y_norm;
				}
			}
		}
	}

	if ( sign == FFTW_BACKWARD) {
		for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {
			for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {
//				for ( t = 0 ; t < Param->twoT_final; t++ ) for ( s = 0 ; s < 2 ; s++ ) {

					c = coord2( 0, 0, y, x, Param );
					fftw_z_in[0][0] = fftw_4D_fft[c][s][0][q][p];
					fftw_z_in[0][1] = fftw_4D_fft[c][s][1][q][p];

					fft_execute_fixIII( fftw_z_in, fftw_z_out, fixZ, sign, Param->Z_final, Param->twoZ_final, 3 );

					for ( z = 0 ; z < Param->twoZ_final; z++ ) {
						c = coord2( 0, z, y, x, Param );
						fftw_4D_fft[c][s][0][q][p] = fftw_z_out[z][0] / Z_norm;
						fftw_4D_fft[c][s][1][q][p] = fftw_z_out[z][1] / Z_norm;
					}

//				}

				for ( z = 0 ; z < Param->twoZ_final; z++ ) for ( r = 0 ; r < 2 ; r++ ) {

					c = coord2( 0, z, y, x, Param );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][r][q][p];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][r][q][p];

					fft_execute_fixIII( fftw_t_in, fftw_t_out, fixT, sign, Param->T_final, Param->twoT_final, 4 );

// ### t000
					for ( t = 0 ; t < Param->twoT_final; t++ ) {
						c = coord2( t, z, y, x, Param );
						fftw_4D_fft[c][0][r][q][p] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][r][q][p] = fftw_t_out[t][1] / T_norm;
					}

				}
			}
		}
	}
}
