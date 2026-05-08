#include "util.h"
#include "istLoop.h"
#include "fft_util.h"
#include "fft_full.h"
#include "fft_partialI.h"

void	calculate_inv_pointsp( fftw_complex* inv_pointspread, param_t *p, super_t s ) {

	fftw_complex*	pointspread;
	fftw_complex*	sched;
	int	i, q;

	pointspread = (fftw_complex*)malloc( p->twoX_final * sizeof(fftw_complex) );
	sched = (fftw_complex*)malloc( p->twoX_final * sizeof(fftw_complex) );

	for ( i = 0 ; i < p->twoX_final ; i++ ) {
		sched[i][0] = 0.0;
		sched[i][1] = 0.0;
	}

	i = 0 ; 
		for ( q = 0 ; q < (s.Sampling).obtained.n ; q++ ) {
                int     eq = (s.Sampling).obtained.v[q];
		sched[eq][0] = 1.0;
	}

	fftw_1D( sched, pointspread, FFTW_FORWARD, s.p, s );

	for ( i = 0 ; i < p->twoX_final ; i++ ) {
		inv_pointspread[i][0] = 1.0 / pointspread[i][0];
		fprintf( stderr, "+++ %d %lf %lf\n", i,
				pointspread[i][0],
				inv_pointspread[i][0]) ;
	}

	return;
   
}

void	fft_execute_fixI( fftw_complex* fftw_in, fftw_complex* fftw_out, int fixI, int sign, int I_final, int twoI_final, int dimension )
{

	int	i;

	if ( sign == FFTW_FORWARD ) {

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
			default : {
				fprintf( stderr, "Unknown case fftw_execute_fixI Forward\n");
				exit ( 1 );
			} break;
		}

		if ( !has_initF ) {
 			double	c = 2.0 * 3.1415926535 * fixI / ( twoI_final );

			for ( i = 0 ; i < twoI_final ; i++ ) {
				double	ci = c*i;
				cos_table[i] = cos( ci );
				sin_table[i] = sin( ci );
			}
			has_initF= 1;
		}


		for ( i = 0 ; i < twoI_final ; i++ ) {
	
			fftw_out[i][0] = 0.0;
			fftw_out[i][1] = 0.0;
		}

//		fprintf( stderr, "%lf\n", fftw_in[0][0]) ;

		for ( i = 0 ; i < twoI_final ; i++ ) {
			double	c_ci = cos_table[i];
			double	s_ci = sin_table[i];

//			fprintf( stderr, "--- %d %lf\n", i, fftw_in[i][0]) ;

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
			default : {
				fprintf( stderr, "Unknown case fftw__execute_fixI Backward\n");
				exit ( 1 );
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
			double	s_ci = -sin_table[i];
			double	c_ai = apod_table[i];
			fftw_out[i][0] += fftw_in[0][0]*c_ci + fftw_in[0][1]*s_ci;
			fftw_out[i][1] += fftw_in[0][0]*s_ci - fftw_in[0][1]*c_ci;
//			fftw_out[i][0] += c_ai * (fftw_in[0][0]*c_ci + fftw_in[0][1]*s_ci);
//			fftw_out[i][1] += c_ai * (fftw_in[0][0]*s_ci - fftw_in[0][1]*c_ci);
		}
	}
}

void	fftw_1D_fixI_X( fftw_complex* fftw_1D_in, fftw_complex* fftw_1D_fft, int fixX, int sign, param_t *Param, super_t s)
{
	void	*int_mats[5] = { NULL, NULL, NULL, NULL, NULL };
	fftw_complex	*int_in = NULL, *int_fft = NULL, *int_tmp = NULL, *int_res = NULL, *int_tmp2 = NULL;

	static	fftw_complex	*fftw_x_in = NULL;
	static	fftw_complex	*fftw_x_out = NULL;
	static	fftw_complex	*dummy = NULL;

	int 	x;
	int	c = 0;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( Param->twoX_final ) : 1.0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !dummy) dummy = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );

	if ( sign == FFTW_FORWARD) {
		int_mats[0] = fftw_1D_in;
		int_mats[1] = int_fft = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
		int_mats[2] = int_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
		int_mats[3] = int_res = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );

for ( x = 0 ; x < Param->twoX_final; x++ ) {
	c = coord2( 0, 0, 0, x, Param );
	int_fft[c][0] = int_tmp[c][0] = int_res[c][0] = 0.0;
	int_fft[c][1] = int_tmp[c][1] = int_res[c][1] = 0.0;
}

		copy_1D( fftw_1D_in, dummy,s.p );

for ( x = 0 ; x < Param->X_final; x++ ) {
	c = coord2( 0, 0, 0, x, Param );
	fprintf( stderr, "-xox- %lf %lf\n", fftw_1D_in[c][0], dummy[c][0]) ;
}
//		fprintf( stderr, "at partial loop\n") ;
		istLoop( int_mats, s.Sampling, s.All, s.l2r_fp, s.N, s.N_iter, s.N_init, s.arg, s.p );
//		fprintf( stderr, "end partial loop\n") ;

		copy_1D( int_mats[3], fftw_1D_in, s.p );
		copy_1D( int_mats[3], fftw_1D_fft, s.p );
#if(0)
for ( x = 0 ; x < Param->X_final; x++ ) {
	c = coord2( 0, 0, 0, x, Param );
	fprintf( stderr, "-xox- %lf %lf\n", fftw_1D_in[c][0], fftw_1D_in[0][0]*dummy[c][0]/dummy[0][0]) ;
}
		for ( x = 0 ; x < Param->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, Param );
			fftw_x_in[x][0] = fftw_1D_in[c][0];
			fftw_x_in[x][1] = fftw_1D_in[c][1];\
			fftw_1D_fft[c][0] = 0.0;
			fftw_1D_fft[c][1] = 0.0;
		}

		fft_execute_fixI( fftw_x_in, fftw_x_out, fixX, sign, Param->X_final, Param->twoX_final, 1 );


		c = coord2( 0, 0, 0, fixX, Param );
			fftw_1D_fft[c][0] = fftw_x_out[0][0] / X_norm;
			fftw_1D_fft[c][1] = fftw_x_out[0][1] / X_norm;
//			fprintf( stderr, "fix %d, %lf\n", fixX, fftw_x_out[c][0]) ;
		for ( x = 0 ; x < Param->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, Param );
	//		fftw_1D_fft[c][0] = fftw_x_out[c][0] / X_norm;
	//		fftw_1D_fft[c][1] = fftw_x_out[c][1] / X_norm;
			fprintf( stderr, "-o- %lf\n", fftw_1D_fft[c][0]) ;
		}
#endif

	if (0) {

	fftw_complex	inv_pointspread[Param->twoX_final];

		calculate_inv_pointsp( inv_pointspread, Param, s );
		for ( x = 0 ; x < Param->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, Param );
	//		fftw_1D_fft[c][0] = fftw_x_out[c][0] / X_norm;
	//		fftw_1D_fft[c][1] = fftw_x_out[c][1] / X_norm;
			fprintf( stderr, "-o- %lf\n", fftw_1D_fft[c][0]) ;
		}

		for ( x = 0 ; x < Param->twoX_final; x++ ) {
			fprintf( stderr, "-x- %le ", fftw_1D_fft[x][0]) ;
//			fprintf( stderr, "- %le ", inv_pointspread[x][0]) ;
			fftw_1D_fft[x][0] = inv_pointspread[x][0]*fftw_x_out[x][0] ;
			fftw_1D_fft[x][1] = inv_pointspread[x][0]*fftw_x_out[x][1] ;
			fprintf( stderr, " %le\n", fftw_1D_fft[x][0]) ;
		}
			
		return;
		
		if(0){
			
		int_mats[0] = fftw_1D_fft;
		int_mats[1] = int_fft = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
		int_mats[2] = int_tmp = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );
		int_mats[3] = int_res = fftw_malloc( Param->ft_end * sizeof( fftw_complex ) );

//		fprintf( stderr, "at partial loop\n") ;
		istLoop( int_mats, s.Sampling, s.All, s.l2r_fp, s.N, s.N_iter, s.N_init, s.arg, s.p );
//		fprintf( stderr, "end partial loop\n") ;

		copy_1D( int_mats[3], fftw_1D_fft, s.p );

//for ( x = 0 ; x < Param->twoX_final; x++ ) {
//	c = coord2( 0, 0, 0, x, Param );
//	fprintf( stderr, "-ooo- %lf\n", fftw_1D_fft[c][0]) ;
//}

	}}}

	if ( sign == FFTW_BACKWARD) {

		for ( x = 0 ; x < Param->twoX_final; x++ ) setS_1D( fftw_x_in[x], 0.0 );

		c = coord2( 0, 0, 0, fixX, Param );
		fftw_x_in[0][0] = fftw_1D_in[c][0];
		fftw_x_in[0][1] = fftw_1D_in[c][1];

		fft_execute_fixI( fftw_x_in, fftw_x_out, fixX, sign, Param->Y_final, Param->twoX_final, 1 );

		for ( x = 0 ; x < Param->twoX_final; x++ ) {
			c = coord2( 0, 0, 0, x, Param );
			fftw_1D_fft[c][0] = fftw_x_out[x][0] / X_norm;
			fftw_1D_fft[c][1] = fftw_x_out[x][1] / X_norm;
		}
	}
}

void	fftw_2D_fixI_Y( fftw_quart* fftw_2D_in, fftw_quart* fftw_2D_fft, int fixY, int sign, param_t *Param )
{
	static	fftw_complex	*fftw_x_in = NULL;
	static	fftw_complex	*fftw_x_out = NULL;
	static	fftw_complex	*fftw_y_in = NULL;
	static	fftw_complex	*fftw_y_out = NULL;

	static	fftw_plan	forw_oneD_x_plan = NULL;
	static	fftw_plan	forw_oneD_y_plan = NULL;

	static	fftw_plan	back_oneD_x_plan = NULL;
	static	fftw_plan	back_oneD_y_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( Param->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( Param->twoY_final ) : 1.0;

	int 	x, y;
	int 	p, q;
	int	c = 0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( Param->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( Param->twoY_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( Param->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( Param->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	if ( sign == FFTW_FORWARD) {
		for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {

			for ( y = 0 ; y < Param->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, Param );
				fftw_y_in[y][0] = fftw_2D_in[c][0][p];
				fftw_y_in[y][1] = fftw_2D_in[c][1][p];
				fftw_2D_fft[c][0][p] = 0.0;
				fftw_2D_fft[c][1][p] = 0.0;
			}

			fft_execute_fixI( fftw_y_in, fftw_y_out, fixY, sign, Param->Y_final, Param->twoY_final, 2 );

			c = coord2( 0, 0, fixY, x, Param );
			fftw_2D_fft[c][0][p] = fftw_y_out[0][0] / Y_norm;
			fftw_2D_fft[c][1][p] = fftw_y_out[0][1] / Y_norm;
		}
	}
	else {
		copy_2D( fftw_2D_in, fftw_2D_fft, Param );
	}

	for ( q = 0 ; q < 2 ; q++ ) {
		for ( x = 0 ; x < Param->twoX_final; x++ ) {
			c = coord2( 0, 0, fixY, x, Param );
			fftw_x_in[x][0] = fftw_2D_fft[c][q][0];
			fftw_x_in[x][1] = fftw_2D_fft[c][q][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

		for ( x = 0 ; x < Param->twoX_final; x++ ) {
			c = coord2( 0, 0, fixY, x, Param );
			fftw_2D_fft[c][q][0] = fftw_x_out[x][0] / X_norm;
			fftw_2D_fft[c][q][1] = fftw_x_out[x][1] / X_norm;
		}

	}

	if ( sign == FFTW_BACKWARD) {
		for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {

			for ( y = 0 ; y < Param->twoY_final; y++ ) setS_1D( fftw_y_in[y], 0.0 );

			c = coord2( 0, 0, fixY, x, Param );
			fftw_y_in[0][0] = fftw_2D_fft[c][0][p];
			fftw_y_in[0][1] = fftw_2D_fft[c][1][p];

			fft_execute_fixI( fftw_y_in, fftw_y_out, fixY, sign, Param->Y_final, Param->twoY_final, 2 );

			for ( y = 0 ; y < Param->twoY_final; y++ ) {
				c = coord2( 0, 0, y, x, Param );
				fftw_2D_fft[c][0][p] = fftw_y_out[y][0] / Y_norm;
				fftw_2D_fft[c][1][p] = fftw_y_out[y][1] / Y_norm;
			}

		}
	}
}

void	fftw_3D_fixI_Z( fftw_oct* fftw_3D_in, fftw_oct* fftw_3D_fft, int fixZ, int sign, param_t *Param )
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

	double	X_norm = (sign == FFTW_BACKWARD) ? ( Param->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( Param->twoY_final ) : 1.0;
	double	Z_norm = (sign == FFTW_BACKWARD) ? ( Param->twoZ_final ) : 1.0;

	int 	x, y, z;
	int 	p, q, r;
	int	c = 0;

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( Param->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( Param->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( Param->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_z_in ) fftw_z_in  = (fftw_complex*) malloc( Param->twoZ_final * sizeof( fftw_complex ) );
	if ( !fftw_z_out) fftw_z_out = (fftw_complex*) malloc( Param->twoZ_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( Param->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_y_plan ) forw_oneD_y_plan = fftw_plan_dft_1d( Param->twoY_final, fftw_y_in, fftw_y_out, FFTW_FORWARD, FFTW_ESTIMATE );

	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( Param->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( Param->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	if ( sign == FFTW_FORWARD) {
		for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {
			for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {

				for ( z = 0 ; z < Param->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, Param );
					fftw_z_in[z][0] = fftw_3D_in[c][0][q][p];
					fftw_z_in[z][1] = fftw_3D_in[c][1][q][p];
					fftw_3D_fft[c][0][q][p] = 0.0;
					fftw_3D_fft[c][1][q][p] = 0.0;
				}


				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, Param->Z_final, Param->twoZ_final, 3 );

				c = coord2( 0, fixZ, y, x, Param );
				fftw_3D_fft[c][0][q][p] = fftw_z_out[0][0] / Z_norm;
				fftw_3D_fft[c][1][q][p] = fftw_z_out[0][1] / Z_norm;
			}
		}
	}
	else {
		copy_3D( fftw_3D_in, fftw_3D_fft, Param );
	}

	for ( r = 0 ; r < 2 ; r++ ) {
		for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {

			for ( x = 0 ; x < Param->twoX_final; x++ ) {
				c = coord2( 0, fixZ, y, x, Param );
				fftw_x_in[x][0] = fftw_3D_fft[c][r][q][0];
				fftw_x_in[x][1] = fftw_3D_fft[c][r][q][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

			for ( x = 0 ; x < Param->twoX_final; x++ ) {
				c = coord2( 0, fixZ, y, x, Param );
				fftw_3D_fft[c][r][q][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][r][q][1] = fftw_x_out[x][1] / X_norm;
			}

		}

		for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {

			for ( y = 0 ; y < Param->twoY_final; y++ ) {
				c = coord2( 0, fixZ, y, x, Param );
				fftw_y_in[y][0] = fftw_3D_fft[c][r][0][p];
				fftw_y_in[y][1] = fftw_3D_fft[c][r][1][p];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

			for ( y = 0 ; y < Param->twoY_final; y++ ) {
				c = coord2( 0, fixZ, y, x, Param );
				fftw_3D_fft[c][r][0][p] = fftw_y_out[y][0] / Y_norm;
				fftw_3D_fft[c][r][1][p] = fftw_y_out[y][1] / Y_norm;
			}
		}

	}

	if ( sign == FFTW_BACKWARD) {
		for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {
			for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2; q++ ) {

				for ( z = 0 ; z < Param->twoZ_final; z++ ) setS_1D( fftw_z_in[z], 0.0 );

				c = coord2( 0, fixZ, y, x, Param );
				fftw_z_in[0][0] = fftw_3D_fft[c][0][q][p];
				fftw_z_in[0][1] = fftw_3D_fft[c][1][q][p];

				fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, Param->Z_final, Param->twoZ_final, 3 );

				for ( z = 0 ; z < Param->twoZ_final; z++ ) {
					c = coord2( 0, z, y, x, Param );
					fftw_3D_fft[c][0][q][p] = fftw_z_out[z][0] / Z_norm;
					fftw_3D_fft[c][1][q][p] = fftw_z_out[z][1] / Z_norm;
				}
			}
		}
	}
}

void	fftw_4D_fixI_ZT( fftw_hex* fftw_4D_in, fftw_hex* fftw_4D_fft, int fixZ, int fixT, int sign, param_t *Param )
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

	if ( sign == FFTW_FORWARD) {
		for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {
			for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {
				for ( z = 0 ; z < Param->twoZ_final; z++ ) for ( r = 0 ; r < 2 ; r++ ) {

					for ( t = 0 ; t < Param->twoT_final; t++ ) {
						c = coord2( t, z, y, x, Param );
						fftw_t_in[t][0] = fftw_4D_in[c][0][r][q][p];
						fftw_t_in[t][1] = fftw_4D_in[c][1][r][q][p];
						fftw_4D_fft[c][0][r][q][p] = 0.0;
						fftw_4D_fft[c][1][r][q][p] = 0.0;
					}

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, Param->T_final, Param->twoT_final, 4 );

					c = coord2( fixT, z, y, x, Param );
					fftw_4D_fft[c][0][r][q][p] = fftw_t_out[0][0] / T_norm;
					fftw_4D_fft[c][1][r][q][p] = fftw_t_out[0][1] / T_norm;
				}

				for ( s = 0 ; s < 2 ; s++ ) {

					for ( z = 0 ; z < Param->twoZ_final; z++ ) {
						c = coord2( fixT, z, y, x, Param );
						fftw_z_in[z][0] = fftw_4D_fft[c][s][0][q][p];
						fftw_z_in[z][1] = fftw_4D_fft[c][s][1][q][p];
					}

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, Param->Z_final, Param->twoZ_final, 3 );

					c = coord2( fixT, fixZ, y, x, Param );
					fftw_4D_fft[c][s][0][q][p] = fftw_z_out[0][0] / Z_norm;
					fftw_4D_fft[c][s][1][q][p] = fftw_z_out[0][1] / Z_norm;
				}
			}
		}
	}
	else {
		copy_4D( fftw_4D_in, fftw_4D_fft, Param );
	}

	for ( s = 0 ; s < 2 ; s++ ) {
		for ( r = 0 ; r < 2 ; r++ ) {
			for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {

				for ( x = 0 ; x < Param->twoX_final; x++ ) {
					c = coord2( fixT, fixZ, y, x, Param );
					fftw_x_in[x][0] = fftw_4D_fft[c][s][r][q][0];
					fftw_x_in[x][1] = fftw_4D_fft[c][s][r][q][1];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

				for ( x = 0 ; x < Param->twoX_final; x++ ) {
					c = coord2( fixT, fixZ, y, x, Param );
					fftw_4D_fft[c][s][r][q][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][s][r][q][1] = fftw_x_out[x][1] / X_norm;
				}
			}

			for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {

				for ( y = 0 ; y < Param->twoY_final; y++ ) {
					c = coord2( fixT, fixZ, y, x, Param );
					fftw_y_in[y][0] = fftw_4D_fft[c][s][r][0][p];
					fftw_y_in[y][1] = fftw_4D_fft[c][s][r][1][p];
				}

				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

				for ( y = 0 ; y < Param->twoY_final; y++ ) {
					c = coord2( fixT, fixZ, y, x, Param );
					fftw_4D_fft[c][s][r][0][p] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][s][r][1][p] = fftw_y_out[y][1] / Y_norm;
				}
			}
		}
	}

	if ( sign == FFTW_BACKWARD) {
		for ( y = 0 ; y < Param->twoY_final; y++ ) for ( q = 0 ; q < 2 ; q++ ) {
			for ( x = 0 ; x < Param->twoX_final; x++ ) for ( p = 0 ; p < 2 ; p++ ) {
				for ( s = 0 ; s < 2 ; s++ ) {

					for ( z = 0 ; z < Param->twoZ_final; z++ ) setS_1D( fftw_z_in[z], 0.0 );

					c = coord2( fixT, fixZ, y, x, Param );
					fftw_z_in[0][0] = fftw_4D_fft[c][s][0][q][p];
					fftw_z_in[0][1] = fftw_4D_fft[c][s][1][q][p];

					fft_execute_fixI( fftw_z_in, fftw_z_out, fixZ, sign, Param->Z_final, Param->twoZ_final, 3 );

					for ( z = 0 ; z < Param->twoZ_final; z++ ) {
						c = coord2( fixT, z, y, x, Param );
						fftw_4D_fft[c][s][0][q][p] = fftw_z_out[z][0] / Z_norm;
						fftw_4D_fft[c][s][1][q][p] = fftw_z_out[z][1] / Z_norm;
					}

				}

				for ( z = 0 ; z < Param->twoZ_final; z++ ) for ( r = 0 ; r < 2 ; r++ ) {

					for ( t = 0 ; t < Param->twoT_final; t++ ) setS_1D( fftw_t_in[t], 0.0 );

					c = coord2( fixT, z, y, x, Param );
					fftw_t_in[0][0] = fftw_4D_fft[c][0][r][q][p];
					fftw_t_in[0][1] = fftw_4D_fft[c][1][r][q][p];

					fft_execute_fixI( fftw_t_in, fftw_t_out, fixT, sign, Param->T_final, Param->twoT_final, 4 );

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
