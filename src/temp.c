#include "util.h"
#include "fft_util.h"
#include "fft_partial.h"

void	fft_execute_fixI( fftw_complex* fftw_in, fftw_complex* fftw_out, int fixI, int sign, int I_final, int twoI_final, int dimension )
{

	int	i;

//fprintf( stderr ,"Entering fft_execute_fixI\n");

	if ( sign == FFTW_FORWARD ) {

		double	c = 2.0 * 3.1415926535 * fixI / ( twoI_final );

		static int	has_initF = 0;

		double* cos_table = NULL;
		double* sin_table = NULL;

		static  double* XcosF = NULL;
		static	double*	XsinF = NULL;

		static  double* YcosF = NULL;
		static	double*	YsinF = NULL;

		static  double* ZcosF = NULL;
		static	double*	ZsinF = NULL;

		static  double* TcosF = NULL;
		static	double*	TsinF = NULL;

		switch ( dimension ) {
			case 1 : {
				if ( !XcosF ) has_initF = 0;
				if ( !XcosF ) XcosF = (double*) malloc( twoI_final * sizeof(double) );
				if ( !XsinF ) XsinF = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = XcosF; sin_table = XsinF;
			} break;
			case 2 : {
				if ( !YcosF ) has_initF = 0;
				if ( !YcosF ) YcosF = (double*) malloc( twoI_final * sizeof(double) );
				if ( !YsinF ) YsinF = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = YcosF; sin_table = YsinF;
			} break;
			case 3 : {
				if ( !ZcosF ) has_initF = 0;
				if ( !ZcosF ) ZcosF = (double*) malloc( twoI_final * sizeof(double) );
				if ( !ZsinF ) ZsinF = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = ZcosF; sin_table = ZsinF;
			} break;
			case 4 : {
				if ( !TcosF ) has_initF = 0;
				if ( !TcosF ) TcosF = (double*) malloc( twoI_final * sizeof(double) );
				if ( !TsinF ) TsinF = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = TcosF; sin_table = TsinF;
			} break;
		}

//		if ( XcosF && cos_table ) fprintf( stderr, "X: 0x%x , 0x%x , %lf , %lf , %d\n",
//						XcosF, cos_table, XcosF[3], cos_table[3], dimension);
//		if ( YcosF && cos_table ) fprintf( stderr, "Y: 0x%x , 0x%x , %lf , %lf , %d\n",
//						YcosF, cos_table, YcosF[3], cos_table[3], dimension);
//		if ( ZcosF && cos_table ) fprintf( stderr, "Z: 0x%x , 0x%x , %lf , %lf , %d\n",
//						ZcosF, cos_table, ZcosF[3], cos_table[3], dimension);
//		if ( TcosF && cos_table ) fprintf( stderr, "T: 0x%x , 0x%x , %lf , %lf , %d\n",
//						TcosF, cos_table, TcosF[3], cos_table[3], dimension);

		if ( !has_initF ) {
			for ( i = 0 ; i < twoI_final ; i++ ) {
				double	ci = c*i;
				cos_table[i] = cos( ci );
				sin_table[i] = sin( ci );
			}
			has_initF = 1;
		}

		for ( i = 0 ; i < twoI_final ; i++ ) {
	
			fftw_out[i][0] = 0.0;
			fftw_out[i][1] = 0.0;
		}


		for ( i = 0 ; i < twoI_final ; i++ ) {
			double	c_ci = cos_table[i];
			double	s_ci = sin_table[i];
	
			fftw_out[0][0] += fftw_in[i][0]*c_ci + fftw_in[i][1]*s_ci ;
			fftw_out[0][1] += fftw_in[i][0]*s_ci - fftw_in[i][1]*c_ci ;
		}

	}
	else if ( sign == FFTW_BACKWARD ) {

		double	c = 2.0 * 3.1415926535 * fixI / ( twoI_final );
		double	a = ( 3.1415926535 / 2.0 ) / ( twoI_final );

		static	int	has_initB = 0;

		double* cos_table = NULL;
		double* sin_table = NULL;
		double* apod_table = NULL;

		static  double* XcosB = NULL;
		static	double*	XsinB = NULL;
		static	double*	Xapod = NULL;

		static  double* YcosB = NULL;
		static	double*	YsinB = NULL;
		static	double*	Yapod = NULL;

		static  double* ZcosB = NULL;
		static	double*	ZsinB = NULL;
		static	double*	Zapod = NULL;

		static  double* TcosB = NULL;
		static	double*	TsinB = NULL;
		static	double*	Tapod = NULL;

		switch ( dimension ) {
			case 1 : {
				if ( !XcosB ) has_initB = 0;
				if ( !XcosB ) XcosB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !XsinB ) XsinB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Xapod ) Xapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = XcosB; sin_table = XsinB; apod_table = Xapod;
			} break;
			case 2 : {
				if ( !YcosB ) has_initB = 0;
				if ( !YcosB ) YcosB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !YsinB ) YsinB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Yapod ) Yapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = YcosB; sin_table = YsinB; apod_table = Yapod;
			} break;
			case 3 : {
				if ( !ZcosB ) has_initB = 0;
				if ( !ZcosB ) ZcosB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !ZsinB ) ZsinB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Zapod ) Zapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = ZcosB; sin_table = ZsinB; apod_table = Zapod;
			} break;
			case 4 : {
				if ( !TcosB ) has_initB = 0;
				if ( !TcosB ) TcosB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !TsinB ) TsinB = (double*) malloc( twoI_final * sizeof(double) );
				if ( !Tapod ) Tapod = (double*) malloc( twoI_final * sizeof(double) );
				cos_table = TcosB; sin_table = TsinB; apod_table = Tapod;
			} break;
		}

		if ( !has_initB ) {
			for ( i = 0 ; i < twoI_final ; i++ ) {
				double	ci = c*i;
				cos_table[i] = cos( ci );
				sin_table[i] = sin( ci );
				apod_table[i] = cos( a*i );
			}
			has_initB = 1;
		}

		for ( i = 0 ; i < twoI_final ; i++ ) {
	
			fftw_out[i][0] = 0.0;
			fftw_out[i][1] = 0.0;
		}

		for ( i = 0 ; i < twoI_final ; i++ ) {
			double	c_ci = cos_table[i];
			double	s_ci = sin_table[i];
			double	c_ai = apod_table[i];
			fftw_out[i][0] += c_ai * (fftw_in[0][0]*c_ci + fftw_in[0][1]*s_ci);
			fftw_out[i][1] += c_ai * (fftw_in[0][0]*s_ci - fftw_in[0][1]*c_ci);
		}
	}
//fprintf( stderr, "Exiting fft_execute_fixI\n" );
}

void	fftw_1D_fixX( fftw_complex* fftw_1D_in, fftw_complex* fftw_1D_fft, int fixX, int sign, param_t *p )
{
	static	fftw_complex	*fftw_x_in = NULL;
	static	fftw_complex	*fftw_x_out = NULL;

	int 	x;
	int	c = 0;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );

	if ( sign == FFTW_FORWARD) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, p );
			fftw_x_in[x][0] = fftw_1D_in[c][0];
			fftw_x_in[x][1] = fftw_1D_in[c][1];
		}

		fft_execute_fixI( fftw_x_in, fftw_x_out, fixX, sign, p->X_final, p->twoX_final, 1 );

		c = coord2( 0, 0, 0, 0, p );
		fftw_1D_fft[c][0] = fftw_x_out[0][0] / X_norm;
		fftw_1D_fft[c][1] = fftw_x_out[0][1] / X_norm;

	}
	else if ( sign == FFTW_BACKWARD ) {
		copy_1D( fftw_1D_in, fftw_1D_fft, p );
	}	

	if ( sign == FFTW_BACKWARD) {

		c = coord2( 0, 0, 0, 0, p );
		fftw_x_in[0][0] = fftw_1D_fft[c][0];
		fftw_x_in[0][1] = fftw_1D_fft[c][1];

		fft_execute_fixI( fftw_x_in, fftw_x_out, fixX, sign, p->Y_final, p->twoX_final, 1 );

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, p );
			fftw_1D_fft[c][0] = fftw_x_out[x][0] / X_norm;
			fftw_1D_fft[c][1] = fftw_x_out[x][1] / X_norm;
		}
	}
}

void	fftw_2D_fixY( fftw_quart* fftw_2D_in, fftw_quart* fftw_2D_fft, int fixY, int sign, param_t *p )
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

			fft_execute_fixI( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

			c = coord2( 0, 0, 0, x, p );
			fftw_2D_fft[c][0][0] = fftw_y_out[0][0] / Y_norm;
			fftw_2D_fft[c][1][0] = fftw_y_out[0][1] / Y_norm;

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, p );
				fftw_y_in[y][0] = fftw_2D_fft[c][0][1];
				fftw_y_in[y][1] = fftw_2D_fft[c][1][1];
			}

			fft_execute_fixI( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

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

			fft_execute_fixI( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, p );
				fftw_2D_fft[c][0][0] = fftw_y_out[y][0] / Y_norm;
				fftw_2D_fft[c][1][0] = fftw_y_out[y][1] / Y_norm;
			}

			c = coord2( 0, 0, 0, x, p );
			fftw_y_in[0][0] = fftw_2D_fft[c][0][1];
			fftw_y_in[0][1] = fftw_2D_fft[c][1][1];

			fft_execute_fixI( fftw_y_in, fftw_y_out, fixY, sign, p->Y_final, p->twoY_final, 2 );

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, p );
				fftw_2D_fft[c][0][1] = fftw_y_out[y][0] / Y_norm;
				fftw_2D_fft[c][1][1] = fftw_y_out[y][1] / Y_norm;
			}

		}
	}
}

void	fftw_3D_fixZ( fftw_oct* fftw_3D_in, fftw_oct* fftw_3D_fft, int fixZ, int sign, param_t *p )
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

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				c = coord2( 0, 0, y, x, p );
				fftw_3D_fft[c][0][0][0] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][0][0] = fftw_z_out[0][1] / Z_norm;

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_z_in[z][0] = fftw_3D_fft[c][0][0][1];
					fftw_z_in[z][1] = fftw_3D_fft[c][1][0][1];
				}

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				c = coord2( 0, 0, y, x, p );
				fftw_3D_fft[c][0][0][1] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][0][1] = fftw_z_out[0][1] / Z_norm;

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_z_in[z][0] = fftw_3D_fft[c][0][1][0];
					fftw_z_in[z][1] = fftw_3D_fft[c][1][1][0];
				}

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				c = coord2( 0, 0, y, x, p );
				fftw_3D_fft[c][0][1][0] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][1][0] = fftw_z_out[0][1] / Z_norm;

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_z_in[z][0] = fftw_3D_fft[c][0][1][1];
					fftw_z_in[z][1] = fftw_3D_fft[c][1][1][1];
				}

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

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

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[c][0][0][0] = fftw_z_out[z][0] / Z_norm;
					fftw_3D_fft[c][1][0][0] = fftw_z_out[z][1] / Z_norm;
				}

				c = coord2( 0, 0, y, x, p );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][0][1];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][0][1];

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[c][0][0][1] = fftw_z_out[z][0] / Z_norm;
					fftw_3D_fft[c][1][0][1] = fftw_z_out[z][1] / Z_norm;
				}

				c = coord2( 0, 0, y, x, p );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][1][0];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][1][0];

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[c][0][1][0] = fftw_z_out[z][0] / Z_norm;
					fftw_3D_fft[c][1][1][0] = fftw_z_out[z][1] / Z_norm;
				}

				c = coord2( 0, 0, y, x, p );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][1][1];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][1][1];

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, p );
					fftw_3D_fft[z][0][1][1] = fftw_z_out[0][0] / Z_norm;
					fftw_3D_fft[z][1][1][1] = fftw_z_out[0][1] / Z_norm;
				}
			}
		}
	}
}

void	fftw_4D_fixZT( fftw_hex* fftw_4D_in, fftw_hex* fftw_4D_fft, int fixZ, int fixT, int sign, param_t *p )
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

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( p->twoY_final ) : 1.0;
	double	Z_norm = (sign == FFTW_BACKWARD) ? ( p->twoZ_final ) : 1.0;
	double	T_norm = (sign == FFTW_BACKWARD) ? ( p->twoT_final ) : 1.0;

	int 	x, y, z, t;
	int	c = 0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_z_in ) fftw_z_in  = (fftw_complex*) malloc( p->twoZ_final * sizeof( fftw_complex ) );
	if ( !fftw_z_out) fftw_z_out = (fftw_complex*) malloc( p->twoZ_final * sizeof( fftw_complex ) );
	if ( !fftw_t_in ) fftw_t_in  = (fftw_complex*) malloc( p->twoT_final * sizeof( fftw_complex ) );
	if ( !fftw_t_out) fftw_t_out = (fftw_complex*) malloc( p->twoT_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_y_plan ) forw_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_FORWARD, FFTW_ESTIMATE );

	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	copy_4D( fftw_4D_in, fftw_4D_fft, p );

fprintf( stderr, "Entering fftw_4D_fixZT: sign = %d, fixX = %d, fixY = %d, fixZ = %d, fixT = %d\n\n",
		sign, p->fixX, p->fixY, p->fixZ, p->fixT );

	if ( sign == FFTW_FORWARD) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
fprintf( stderr, "FFTW_FORWARD: x = %d/%d %d %d %d\n", x, p->twoX_final, p->twoY_final, p->twoZ_final, p->twoT_final );
			for ( y = 0 ; y < p->twoY_final; y++ ) {
//fprintf( stderr, "FFTW_FORWARD: y = %d/%d\n", y, p->twoY_final );
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
//fprintf( stderr, "FFTW_FORWARD: z = %d/%d\n", z, p->twoZ_final );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
//fprintf( stderr, "FFTW_FORWARD: t = %d/%d\n", t, p->twoT_final );
						c = coord2( t, z, y, x, p );
//fprintf( stderr, "FFTW_FORWARD: c = %d %lf %lf\n", c, fftw_4D_fft[c][0][0][0][0], fftw_4D_fft[c][1][0][0][0] );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][0][0][0];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][0][0][0];
//fprintf( stderr, "FFTW_FORWARD: t = %d %lf %lf\n", t, fftw_t_in[t][0], fftw_t_in[t][1] );
					}

//fprintf( stderr, "FFTW_FORWARD: z = %d/%d\n", z, p->twoZ_final );

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][0][0][0] = fftw_t_out[0][1] / T_norm;

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][0][0][1];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][0][0][1];
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][0][0][1] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][0][0][1] = fftw_t_out[0][1] / T_norm;

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][0][1][0];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][0][1][0];
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][0][1][0] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][0][1][0] = fftw_t_out[0][1] / T_norm;

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][0][1][1];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][0][1][1];
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][0][1][1] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][0][1][1] = fftw_t_out[0][1] / T_norm;

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][1][0][0];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][1][0][0];
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][1][0][0] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][1][0][0] = fftw_t_out[0][1] / T_norm;

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][1][0][1];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][1][0][1];
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][1][0][1] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][1][0][1] = fftw_t_out[0][1] / T_norm;

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][1][1][0];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][1][1][0];
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][1][1][0] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][1][1][0] = fftw_t_out[0][1] / T_norm;

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_t_in[t][0] = fftw_4D_fft[c][0][1][1][1];
						fftw_t_in[t][1] = fftw_4D_fft[c][1][1][1][1];
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					c = coord2( 0, z, y, x, p );
					fftw_4D_fft[c][0][1][1][1] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][1][1][1] = fftw_t_out[0][1] / T_norm;
				}
			}
		}
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {
				for ( t = 0 ; t < p->twoT_final; t++ ) {

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_z_in[z][0] = fftw_4D_fft[c][0][0][0][0];
						fftw_z_in[z][1] = fftw_4D_fft[c][0][1][0][0];
					}

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					c = coord2( t, 0, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_z_out[0][0] / Z_norm;
					fftw_4D_fft[c][0][1][0][0] = fftw_z_out[0][1] / Z_norm;

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_z_in[z][0] = fftw_4D_fft[c][0][0][0][1];
						fftw_z_in[z][1] = fftw_4D_fft[c][0][1][0][1];
					}

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					c = coord2( t, 0, y, x, p );
					fftw_4D_fft[c][0][0][0][1] = fftw_z_out[0][0] / Z_norm;
					fftw_4D_fft[c][0][1][0][1] = fftw_z_out[0][1] / Z_norm;

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_z_in[z][0] = fftw_4D_fft[c][0][0][1][0];
						fftw_z_in[z][1] = fftw_4D_fft[c][0][1][1][0];
					}

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					c = coord2( t, 0, y, x, p );
					fftw_4D_fft[c][0][0][1][0] = fftw_z_out[0][0] / Z_norm;
					fftw_4D_fft[c][0][1][1][0] = fftw_z_out[0][1] / Z_norm;

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_z_in[z][0] = fftw_4D_fft[c][0][0][1][1];
						fftw_z_in[z][1] = fftw_4D_fft[c][0][1][1][1];
					}

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					c = coord2( t, 0, y, x, p );
					
					fftw_4D_fft[c][0][0][1][1] = fftw_z_out[0][0] / Z_norm;
					fftw_4D_fft[c][0][1][1][1] = fftw_z_out[0][1] / Z_norm;
				}
			}
		}
	}

	for ( t = 0 ; t < p->twoY_final; t++ ) {
		for ( z = 0 ; z < p->twoZ_final; z++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {
fprintf( stderr, "BOTH: y = %d/%d\n", y, p->twoY_final );
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					c = coord2( t, z, y, x, p );
					fftw_x_in[x][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_x_in[x][1] = fftw_4D_fft[c][0][0][0][1];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][0][0][0][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_fft[c][0][0][1][0];
					fftw_x_in[x][1] = fftw_4D_fft[c][0][0][1][1];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

				for ( x = 0 ; x < p->twoX_final; x++ ) {
					c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][1][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][0][0][1][1] = fftw_x_out[x][1] / X_norm;
				}
			}

			for ( x = 0 ; x < p->twoX_final; x++ ) {
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					c = coord2( t, z, y, x, p );
					fftw_y_in[y][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_y_in[y][1] = fftw_4D_fft[c][0][0][1][0];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

				for ( y = 0 ; y < p->twoY_final; y++ ) {
					c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][0][0][1][0] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][0][0][0][1];
					fftw_y_in[y][1] = fftw_4D_fft[c][0][0][1][1];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

				for ( y = 0 ; y < p->twoY_final; y++ ) {
					c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][1] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][0][0][1][1] = fftw_y_out[y][1] / Y_norm;
				}
			}
		}
	}

	if ( sign == FFTW_BACKWARD) {
		for ( t = 0 ; t < p->twoT_final; t++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {
				for ( x = 0 ; x < p->twoX_final; x++ ) {

					c = coord2( t, 0, y, x, p );
					fftw_z_in[0][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_z_in[0][1] = fftw_4D_fft[c][0][1][0][0];

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][0][0] = fftw_z_out[z][0] / Z_norm;
						fftw_4D_fft[c][0][1][0][0] = fftw_z_out[z][1] / Z_norm;
					}

					c = coord2( t, 0, y, x, p );
					fftw_z_in[0][0] = fftw_4D_fft[c][0][0][0][1];
					fftw_z_in[0][1] = fftw_4D_fft[c][0][1][0][1];

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][0][1] = fftw_z_out[z][0] / Z_norm;
						fftw_4D_fft[c][0][1][0][1] = fftw_z_out[z][1] / Z_norm;
					}

					c = coord2( t, 0, y, x, p );
					fftw_z_in[0][0] = fftw_4D_fft[c][0][0][1][0];
					fftw_z_in[0][1] = fftw_4D_fft[c][0][1][1][0];

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][1][0] = fftw_z_out[z][0] / Z_norm;
						fftw_4D_fft[c][0][1][1][0] = fftw_z_out[z][1] / Z_norm;
					}

					c = coord2( t, 0, y, x, p );
					fftw_z_in[0][0] = fftw_4D_fft[c][0][0][1][1];
					fftw_z_in[0][1] = fftw_4D_fft[c][0][1][1][1];

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, p->Z_final, p->twoZ_final, 3 );

					for ( z = 0 ; z < p->twoZ_final; z++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][1][1] = fftw_z_out[z][0] / Z_norm;
						fftw_4D_fft[c][0][1][1][1] = fftw_z_out[z][1] / Z_norm;
					}
				}
			}
		}

		for ( z = 0 ; z < p->twoZ_final; z++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {
				for ( x = 0 ; x < p->twoX_final; x++ ) {
O
					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][0][0][0];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][0][0] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][0][0][0] = fftw_t_out[t][1] / T_norm;
					}

					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][0][0][1];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][0][0][1];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][0][1] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][0][0][1] = fftw_t_out[t][1] / T_norm;
					}

					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][0][1][0];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][0][1][0];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][1][0] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][0][1][0] = fftw_t_out[t][1] / T_norm;
					}

					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][0][1][1];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][0][1][1];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][1][0][0] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][1][0][0] = fftw_t_out[t][1] / T_norm;
					}

					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][1][0][0];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][1][0][0];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][1][0][1] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][1][0][1] = fftw_t_out[t][1] / T_norm;
					}

					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][1][0][1];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][1][0][1];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][1][1][1] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][1][1][1] = fftw_t_out[t][1] / T_norm;
					}

					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][1][1][1];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][1][1][1];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][0][0] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][0][0][0] = fftw_t_out[t][1] / T_norm;
					}

					c = coord2( 0, z, y, x, p );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][0][0][0];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, p->T_final, p->twoT_final, 4 );

					for ( t = 0 ; t < p->twoT_final; t++ ) {
						c = coord2( t, z, y, x, p );
						fftw_4D_fft[c][0][0][0][0] = fftw_t_out[t][0] / T_norm;
						fftw_4D_fft[c][1][0][0][0] = fftw_t_out[t][1] / T_norm;
					}
				}
			}
		}
	}

fprintf( stderr, "Exiting fftw_4D_fixZT\n");
}
