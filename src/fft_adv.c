#include "util.h"

double  soft_threshold( double f, double t )
{
        if ( f > 0 ) {
                if ( (f-t) > 0 ) {
                        return (f-t);
                }
                else {
                        return (0.0);
                }
        }
        else {
                if ( (f+t) < 0 ) {
                        return (f+t);
                }
                else {
                        return (0.0);
                }
        }
}

void	threshold_1D( fftw_complex* f, fftw_complex* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = sqrt( f[i][0]*f[i][0] + f[i][1]*f[i][1] ) ;
		s = soft_threshold( v, t );

		d[i][0] = s/v * f[i][0];
		d[i][1] = s/v * f[i][1];
	}
}

double	find_threshold_1D( fftw_complex* f, param_t *p )
{
	double	t[2];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 2 ; i++ ) t[i] = 0.0;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( (v = sqrt( f[i][0]*f[i][0] + f[i][1]*f[i][1] ) ) > t[0] ) t[0] = v;
	}

	return ( t[0] );
}

void	threshold_2D( fftw_quart* f, fftw_quart* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = sqrt( f[i][0][0]*f[i][0][0] + f[i][1][0]*f[i][1][0] +
			  f[i][0][1]*f[i][0][1] + f[i][1][1]*f[i][1][1] ) ;
		s = soft_threshold( v, t );

		d[i][0][0] = s/v * f[i][0][0];
		d[i][1][0] = s/v * f[i][1][0];
		d[i][0][1] = s/v * f[i][0][1];
		d[i][1][1] = s/v * f[i][1][1];
	}
}

double	find_threshold_2D( fftw_quart* f, param_t *p )
{
	double	t[4];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 4 ; i++ ) t[i] = 0.0;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( (v = sqrt( f[i][0][0]*f[i][0][0] + f[i][1][0]*f[i][1][0] +
				f[i][0][1]*f[i][0][1] + f[i][1][1]*f[i][1][1]) ) > t[0] ) t[0] = v;
	}

	return ( t[0] );
}

void	threshold_3D( fftw_oct* f, fftw_oct* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = sqrt( f[i][0][0][0]*f[i][0][0][0] + f[i][1][0][0]*f[i][1][0][0] +
			  f[i][0][1][0]*f[i][0][1][0] + f[i][1][1][0]*f[i][1][1][0] +
			  f[i][0][0][1]*f[i][0][0][1] + f[i][1][0][1]*f[i][1][0][1] +
			  f[i][0][1][1]*f[i][0][1][1] + f[i][1][1][1]*f[i][1][1][1] ) ;
		s = soft_threshold( v, t );

		d[i][0][0][0] = s/v * f[i][0][0][0];
		d[i][1][0][0] = s/v * f[i][1][0][0];
		d[i][0][1][0] = s/v * f[i][0][1][0];
		d[i][1][1][0] = s/v * f[i][1][1][0];
		d[i][0][0][1] = s/v * f[i][0][0][1];
		d[i][1][0][1] = s/v * f[i][1][0][1];
		d[i][0][1][1] = s/v * f[i][0][1][1];
		d[i][1][1][1] = s/v * f[i][1][1][1];
	}
}

void	threshold_4D( fftw_hex* f, fftw_hex* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = sqrt( f[i][0][0][0][0]*f[i][0][0][0][0] + f[i][1][0][0][0]*f[i][1][0][0][0] +
			  f[i][0][1][0][0]*f[i][0][1][0][0] + f[i][1][1][0][0]*f[i][1][1][0][0] +
			  f[i][0][0][1][0]*f[i][0][0][1][0] + f[i][1][0][1][0]*f[i][1][0][1][0] +
			  f[i][0][1][1][0]*f[i][0][1][1][0] + f[i][1][1][1][0]*f[i][1][1][1][0] +
			  f[i][0][0][0][1]*f[i][0][0][0][1] + f[i][1][0][0][1]*f[i][1][0][0][1] +
			  f[i][0][1][0][1]*f[i][0][1][0][1] + f[i][1][1][0][1]*f[i][1][1][0][1] +
			  f[i][0][0][1][1]*f[i][0][0][1][1] + f[i][1][0][1][1]*f[i][1][0][1][1] +
			  f[i][0][1][1][1]*f[i][0][1][1][1] + f[i][1][1][1][1]*f[i][1][1][1][1] ) ;
		s = soft_threshold( v, t );

		d[i][0][0][0][0] = s/v * f[i][0][0][0][0]; d[i][1][0][0][0] = s/v * f[i][1][0][0][0];
		d[i][0][1][0][0] = s/v * f[i][0][1][0][0]; d[i][1][1][0][0] = s/v * f[i][1][1][0][0];
		d[i][0][0][1][0] = s/v * f[i][0][0][1][0]; d[i][1][0][1][0] = s/v * f[i][1][0][1][0];
		d[i][0][1][1][0] = s/v * f[i][0][1][1][0]; d[i][1][1][1][0] = s/v * f[i][1][1][1][0];
		d[i][0][0][0][1] = s/v * f[i][0][0][0][1]; d[i][1][0][0][1] = s/v * f[i][1][0][0][1];
		d[i][0][1][0][1] = s/v * f[i][0][1][0][1]; d[i][1][1][0][1] = s/v * f[i][1][1][0][1];
		d[i][0][0][1][1] = s/v * f[i][0][0][1][1]; d[i][1][0][1][1] = s/v * f[i][1][0][1][1];
		d[i][0][1][1][1] = s/v * f[i][0][1][1][1]; d[i][1][1][1][1] = s/v * f[i][1][1][1][1];
	}

}

double	find_threshold_3D( fftw_oct* f, param_t *p )
{
	double	t[8];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 8 ; i++ ) t[i] = 0.0;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( (v = sqrt( f[i][0][0][0]*f[i][0][0][0] + f[i][1][0][0]*f[i][1][0][0] +
				f[i][0][1][0]*f[i][0][1][0] + f[i][1][1][0]*f[i][1][1][0] +
				f[i][0][0][1]*f[i][0][0][1] + f[i][1][0][1]*f[i][1][0][1] +
				f[i][0][1][1]*f[i][0][1][1] + f[i][1][1][1]*f[i][1][1][1]) ) > t[0] ) t[0] = v;
	}

	return ( t[0] );
}

double	find_threshold_4D( fftw_hex* f, param_t *p )
{
	double	t[8];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 8 ; i++ ) t[i] = 0.0;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( (v = sqrt( f[i][0][0][0][0]*f[i][0][0][0][0] + f[i][1][0][0][0]*f[i][1][0][0][0] +
				f[i][0][1][0][0]*f[i][0][1][0][0] + f[i][1][1][0][0]*f[i][1][1][0][0] +
				f[i][0][0][1][0]*f[i][0][0][1][0] + f[i][1][0][1][0]*f[i][1][0][1][0] +
				f[i][0][1][1][0]*f[i][0][1][1][0] + f[i][1][1][1][0]*f[i][1][1][1][0] +
				f[i][0][0][0][1]*f[i][0][0][0][1] + f[i][1][0][0][1]*f[i][1][0][0][1] +
				f[i][0][1][0][1]*f[i][0][1][0][1] + f[i][1][1][0][1]*f[i][1][1][0][1] +
				f[i][0][0][1][1]*f[i][0][0][1][1] + f[i][1][0][1][1]*f[i][1][0][1][1] +
				f[i][0][1][1][1]*f[i][0][1][1][1] + f[i][1][1][1][1]*f[i][1][1][1][1]) ) > t[0] ) t[0] = v;
	}

	return ( t[0] );

}

void	reset_1D( fftw_complex* fftw_a, ivect_t missing, double mult, param_t *p ) {
		
	int	i;
	int	x;
//fprintf( stderr, "{%p,%p - %p, %p} ", &(fftw_a[0][0]), &(fftw_a[0][1]), fftw_a[0], &(fftw_a[0]) );
//fprintf( stderr, "{%e,%e} ", fftw_a[0][0], fftw_a[0][1] );
	for ( i = 0 ; i < p->ft_end ; i++ ) multS_1D( fftw_a[i], mult );
//fprintf( stderr, "{%e,%e}\n", fftw_a[0][0], fftw_a[0][1] );

	for ( i = 0 ; i < missing.n ; i++ ) setS_1D( fftw_a[missing.v[i]], 0.0 );

	for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_1D( fftw_a[x], 0.0 );

}

void	reset_2D( fftw_quart* fftw_a, ivect_t missing, double mult, param_t *p ) {
		
	int	i;
	int	x, y;

//	fprintf( stderr, "reset_2D #1\n");
	for ( i = 0 ; i < p->ft_end ; i++ ) {
//		if ( i == (p->ft_end-1) ) fprintf( stderr, "%d %d %p\n", i, p->ft_end, &(fftw_a[i]) );
		multS_2D( fftw_a[i], mult );
	}

//	fprintf( stderr, "reset_2D #2\n");
	for ( i = 0 ; i < missing.n ; i++ ) {
//		if ( i == (missing.n-1) ) fprintf( stderr, "%d %d %p\n", i, missing.n, &(fftw_a[i]) );
		setS_2D( fftw_a[missing.v[i]], 0.0 );
	}

//	fprintf( stderr, "reset_2D #3\n");
	for ( y = p->Y_final ; y < p->twoY_final ; y++ ) {
		for ( x = 0 ; x < p->twoX_final ; x++ ) setS_2D( fftw_a[coord2( 0, 0, y, x, p )], 0.0 );
	}

//	fprintf( stderr, "reset_2D #4\n");
	for ( y = 0 ; y < p->Y_final ; y++ ) {
		for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_2D( fftw_a[coord2( 0, 0, y, x, p )], 0.0 );
	}

//	fprintf( stderr, "reset_2D #5\n");

}

void	reset_3D( fftw_oct* fftw_a, ivect_t missing, double mult, param_t *p  ) {
		
	int	i;

	int	x,y,z;

	for ( i = 0 ; i < p->ft_end ; i++ ) multS_3D( fftw_a[i], mult );

	for ( i = 0 ; i < missing.n ; i++ ) setS_3D( fftw_a[missing.v[i]], 0.0 );

	for ( z = p->Z_final ; z < p->twoZ_final ; z++ ) {
		for ( y = 0 ; y < p->twoY_final ; y++ ) {
			for ( x = 0 ; x < p->twoX_final ; x++ ) setS_3D( fftw_a[coord2( 0, z, y, x, p )], 0.0 );
		}
	}

	for ( z = 0 ; z < p->Z_final ; z++ ) {
		for ( y = p->Y_final ; y < p->twoY_final ; y++ ) {
			for ( x = 0 ; x < p->twoX_final ; x++ ) setS_3D( fftw_a[coord2( 0, z, y, x, p )], 0.0 );
		}

		for ( y = 0 ; y < p->Y_final ; y++ ) {
			for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_3D( fftw_a[coord2( 0, z, y, x, p )], 0.0 );
		}
	}
}

void	reset_4D( fftw_hex* fftw_a, ivect_t missing, double mult, param_t *p  ) {
		
	int	i;

	int	x,y,z,t;

	for ( i = 0 ; i < p->ft_end ; i++ ) multS_4D( fftw_a[i], mult );

	for ( i = 0 ; i < missing.n ; i++ ) setS_4D( fftw_a[missing.v[i]], 0.0 );

        for ( t = p->T_final ; t < p->twoT_final ; t++ ) {
                for ( z = 0 ; z < p->Z_final ; z++ ) {
                        for ( y = 0 ; y < p->twoY_final ; y++ ) {
                                for ( x = 0 ; x < p->twoX_final ; x++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
                        }
                }
        }

        for ( t = 0 ; t < p->T_final ; t++ ) {

                for ( z = p->Z_final ; z < p->twoZ_final ; z++ ) {
                        for ( y = 0 ; y < p->twoY_final ; y++ ) {
                                for ( x = 0 ; x < p->twoX_final ; x++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
                        }
                }

                for ( z = 0 ; z < p->Z_final ; z++ ) {
                        for ( y = p->Y_final ; y < p->twoY_final ; y++ ) {
                                for ( x = 0 ; x < p->twoX_final ; x++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
                        }

                        for ( y = 0 ; y < p->Y_final ; y++ ) {
                                for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
                        }
                }
        }
}

void	fftw_1D( fftw_complex* fftw_1D_in, fftw_complex* fftw_1D_fft, int sign, param_t *p )
{
//	static	fftw_complex	*fftw_in = NULL;
//	static	fftw_complex	*fftw_out = NULL;

	static	fftw_plan	forw_oneD_plan = NULL;
	static	fftw_plan	back_oneD_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;

	int 	x;

//	if ( !fftw_in ) fftw_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
//	if ( !fftw_out) fftw_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_plan ) forw_oneD_plan = fftw_plan_dft_1d( p->twoX_final, fftw_1D_in, fftw_1D_fft, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !back_oneD_plan ) back_oneD_plan = fftw_plan_dft_1d( p->twoX_final, fftw_1D_in, fftw_1D_fft, FFTW_BACKWARD, FFTW_ESTIMATE );

//	for ( x = 0 ; x < p->twoX_final ; x++ ) {
//		fftw_in[x][0] = fftw_1D_in[x][0];
//		fftw_in[x][1] = fftw_1D_in[x][1];
//	}

	if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_plan ); 
	if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_plan ); 

	for ( x = 0 ; x < p->twoX_final ; x++ ) {
		fftw_1D_fft[x][0] /= X_norm;
		fftw_1D_fft[x][1] /= X_norm;
	}

}

void	fftw_2D( fftw_quart* fftw_2D_in, fftw_quart* fftw_2D_fft, int sign, param_t *p )
{
//	static	fftw_complex	*fftw_x_in = NULL;
//	static	fftw_complex	*fftw_x_out = NULL;
//	static	fftw_complex	*fftw_y_in = NULL;
//	static	fftw_complex	*fftw_y_out = NULL;

	fftw_plan	forw_oneD_x0_plan = NULL;
	fftw_plan	forw_oneD_x1_plan = NULL;
	fftw_plan	forw_oneD_y0_plan = NULL;
	fftw_plan	forw_oneD_y1_plan = NULL;

	fftw_plan	back_oneD_x0_plan = NULL;
	fftw_plan	back_oneD_x1_plan = NULL;
	fftw_plan	back_oneD_y0_plan = NULL;
	fftw_plan	back_oneD_y1_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( p->twoY_final ) : 1.0;

	double	N_norm = X_norm * Y_norm;

	int 	c;

	int	xN[] = { p->twoX_final };
	int	yN[] = { p->twoY_final };

//	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
//	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
//	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
//	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );

//	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
//	if ( !forw_oneD_y_plan ) forw_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_FORWARD, FFTW_ESTIMATE );

//	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
//	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );

//	fprintf( stderr, "Enter fftw_2D\n" );
	
//	fprintf( stderr, "fftw_2D_in  %p %p\n", fftw_2D_in[0], fftw_2D_in[p->ft_end-1] );
//	fprintf( stderr, "fftw_2D_fft %p %p\n", fftw_2D_fft[0], fftw_2D_fft[p->ft_end-1] );

	if ( sign == FFTW_FORWARD ) {
//		fprintf( stderr, " - fftw_2D_in  %p %p\n", &(fftw_2D_in[0][0][0]), &(fftw_2D_in[0][0][0])+((p->twoX_final-1)*2+(p->twoY_final-1)*2*p->twoX_final) );
		if ( !forw_oneD_x0_plan ) forw_oneD_x0_plan = fftw_plan_many_dft( 1, xN, p->twoY_final,
										  (fftw_complex*)&(fftw_2D_in[0][0][0]), NULL,
										  2, 2*p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][0][0]), NULL,
										  2, 2*p->twoX_final,
										  FFTW_FORWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after forw_oneD_x0_plan fftw_plan_many_dft\n");

//		fprintf( stderr, " - fftw_2D_in  %p %p\n", (fftw_complex*)&(fftw_2D_in[0][1][0]), (fftw_complex*)(&(fftw_2D_in[0][1][0])+((p->twoX_final-1)*2+(p->twoY_final-1)*2*p->twoX_final)) );
		if ( !forw_oneD_x1_plan ) forw_oneD_x1_plan = fftw_plan_many_dft( 1, xN, p->twoY_final,
										  (fftw_complex*)&(fftw_2D_in[0][1][0]), NULL,
										  2, 2*p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][1][0]), NULL,
										  2, 2*p->twoX_final,
										  FFTW_FORWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after forw_oneD_x1_plan fftw_plan_many_dft\n");

//		fprintf( stderr, " - fftw_2D_fft %p %p\n", &(fftw_2D_fft[0][0][0]), &(fftw_2D_fft[0][0][0])+((p->twoY_final-1)*2*p->twoX_final+(p->twoX_final-1)*2) );
		if ( !forw_oneD_y0_plan ) forw_oneD_y0_plan = fftw_plan_many_dft( 1, yN, p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][0][0]), NULL,
										  2*p->twoX_final, 2,
										  (fftw_complex*)&(fftw_2D_fft[0][0][0]), NULL,
										  2*p->twoX_final, 2,
										  FFTW_FORWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after forw_oneD_y0_plan fftw_plan_many_dft\n");

//		fprintf( stderr, " - fftw_2D_fft %p %p\n", &(fftw_2D_fft[0][1][0]), &(fftw_2D_fft[0][1][0])+((p->twoY_final-1)*2*p->twoX_final+(p->twoX_final-1)*2) );
		if ( !forw_oneD_y1_plan ) forw_oneD_y1_plan = fftw_plan_many_dft( 1, yN, p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][1][0]), NULL,
										  2*p->twoX_final, 2,
										  (fftw_complex*)&(fftw_2D_fft[0][1][0]), NULL,
										  2*p->twoX_final, 2,
										  FFTW_FORWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after forw_oneD_y1_plan fftw_plan_many_dft\n");

		fftw_execute( forw_oneD_x0_plan ); fftw_destroy_plan( forw_oneD_x0_plan );
//		fprintf( stderr, " - after fftw_execute forw_oneD_x0_plan\n" );
		fftw_execute( forw_oneD_x1_plan ); fftw_destroy_plan( forw_oneD_x1_plan );
//		fprintf( stderr, " - after fftw_execute forw_oneD_x1_plan\n" );

		for ( c = 0 ; c < p->ft_end ; c++ ) {
			double temp = fftw_2D_fft[c][0][1]; 
			fftw_2D_fft[c][0][1] = fftw_2D_fft[c][1][0];
			fftw_2D_fft[c][1][0] = temp;
		}
//		fprintf( stderr, " - after swap\n" );
		
		fftw_execute( forw_oneD_y0_plan ); fftw_destroy_plan( forw_oneD_y0_plan );
//		fprintf( stderr, " - after fftw_execute forw_oneD_y0_plan\n" );
		fftw_execute( forw_oneD_y1_plan ); fftw_destroy_plan( forw_oneD_y1_plan );
//		fprintf( stderr, " - after fftw_execute forw_oneD_y1_plan\n" );

		for ( c = 0 ; c < p->ft_end ; c++ ) {
			double temp = fftw_2D_fft[c][0][1]; 
			fftw_2D_fft[c][0][1] = fftw_2D_fft[c][1][0];
			fftw_2D_fft[c][1][0] = temp;
		}

//		fprintf( stderr, " - after re-swap\n" );
	}

	if ( sign == FFTW_BACKWARD ) {
		if ( !back_oneD_x0_plan ) back_oneD_x0_plan = fftw_plan_many_dft( 1, xN, p->twoY_final,
										  (fftw_complex*)&(fftw_2D_in[0][0][0]), NULL,
										  2, 2*p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][0][0]), NULL,
										  2, 2*p->twoX_final,
										  FFTW_BACKWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after back_oneD_x0_plan fftw_plan_many_dft\n");

		if ( !back_oneD_x1_plan ) back_oneD_x1_plan = fftw_plan_many_dft( 1, xN, p->twoY_final,
										  (fftw_complex*)&(fftw_2D_in[0][1][0]), NULL,
										  2, 2*p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][1][0]), NULL,
										  2, 2*p->twoX_final,
										  FFTW_BACKWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after back_oneD_x1_plan fftw_plan_many_dft\n");

		if ( !back_oneD_y0_plan ) back_oneD_y0_plan = fftw_plan_many_dft( 1, yN, p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][0][0]), NULL,
										  2*p->twoX_final, 2,
										  (fftw_complex*)&(fftw_2D_fft[0][0][0]), NULL,
										  2*p->twoX_final, 2,
										  FFTW_BACKWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after back_oneD_y0_plan fftw_plan_many_dft\n");

		if ( !back_oneD_y1_plan ) back_oneD_y1_plan = fftw_plan_many_dft( 1, yN, p->twoX_final,
										  (fftw_complex*)&(fftw_2D_fft[0][1][0]), NULL,
										  2*p->twoX_final, 2,
										  (fftw_complex*)&(fftw_2D_fft[0][1][0]), NULL,
										  2*p->twoX_final, 2,
										  FFTW_BACKWARD, FFTW_ESTIMATE );
//		fprintf( stderr, " - after back_oneD_y1_plan fftw_plan_many_dft\n");

		fftw_execute( back_oneD_x0_plan ); fftw_destroy_plan( back_oneD_x0_plan );
//		fprintf( stderr, " - after fftw_execute back_oneD_x0_plan\n" );
		fftw_execute( back_oneD_x1_plan ); fftw_destroy_plan( back_oneD_x1_plan );
//		fprintf( stderr, " - after fftw_execute back_oneD_x1_plan\n" );

		for ( c = 0 ; c < p->ft_end ; c++ ) {
			double temp = fftw_2D_fft[c][0][1]; 
			fftw_2D_fft[c][0][1] = fftw_2D_fft[c][1][0];
			fftw_2D_fft[c][1][0] = temp;
		}
//		fprintf( stderr, " - after swap\n" );
		
		fftw_execute( back_oneD_y0_plan ); fftw_destroy_plan( back_oneD_y0_plan );
//		fprintf( stderr, " - after fftw_execute back_oneD_y0_plan\n" );
		fftw_execute( back_oneD_y1_plan ); fftw_destroy_plan( back_oneD_y1_plan );
//		fprintf( stderr, " - after fftw_execute back_oneD_y1_plan\n" );

		for ( c = 0 ; c < p->ft_end ; c++ ) {
			double temp = fftw_2D_fft[c][0][1]; 
			fftw_2D_fft[c][0][1] = fftw_2D_fft[c][1][0];
			fftw_2D_fft[c][1][0] = temp;

			fftw_2D_fft[c][0][0] /= N_norm;
			fftw_2D_fft[c][0][1] /= N_norm;
			fftw_2D_fft[c][1][0] /= N_norm;
			fftw_2D_fft[c][1][1] /= N_norm;
		}
//		fprintf( stderr, " - after re-swap\n" );
	}

#if(0)
	for ( y = 0 ; y < p->twoY_final; y++ ) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			int	c = coord2( 0, 0, y, x, p );
			fftw_x_in[x][0] = fftw_2D_in[c][0][0];
			fftw_x_in[x][1] = fftw_2D_in[c][0][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			int	c = coord2( 0, 0, y, x, p );
			fftw_2D_fft[c][0][0] = fftw_x_out[x][0] / X_norm;
			fftw_2D_fft[c][0][1] = fftw_x_out[x][1] / X_norm;
			fftw_x_in[x][0] = fftw_2D_in[c][1][0];
			fftw_x_in[x][1] = fftw_2D_in[c][1][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

		for ( x = 0 ; x < p->twoX_final; x++ ) {
			int	c = coord2( 0, 0, y, x, p );
			fftw_2D_fft[c][1][0] = fftw_x_out[x][0] / X_norm;
			fftw_2D_fft[c][1][1] = fftw_x_out[x][1] / X_norm;
		}
	}

	for ( x = 0 ; x < p->twoX_final; x++ ) {
		for ( y = 0 ; y < p->twoY_final; y++ ) {
			int	c = coord2( 0, 0, y, x, p );
			fftw_y_in[y][0] = fftw_2D_fft[c][0][0];
			fftw_y_in[y][1] = fftw_2D_fft[c][1][0];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

		for ( y = 0 ; y < p->twoY_final; y++ ) {
			int	c = coord2( 0, 0, y, x, p );
			fftw_2D_fft[c][0][0] = fftw_y_out[y][0] / Y_norm;
			fftw_2D_fft[c][1][0] = fftw_y_out[y][1] / Y_norm;
			fftw_y_in[y][0] = fftw_2D_fft[c][0][1];
			fftw_y_in[y][1] = fftw_2D_fft[c][1][1];
		}

		if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
		if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

		for ( y = 0 ; y < p->twoY_final; y++ ) {
			int	c = coord2( 0, 0, y, x, p );
			fftw_2D_fft[c][0][1] = fftw_y_out[y][0] / Y_norm;
			fftw_2D_fft[c][1][1] = fftw_y_out[y][1] / Y_norm;
		}
	}
#endif

//	fprintf( stderr, "Exiting fftw_2D\n" );
}

void	fftw_3D( fftw_oct* fftw_3D_in, fftw_oct* fftw_3D_fft, int sign, param_t *p )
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

	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_z_in ) fftw_z_in  = (fftw_complex*) malloc( p->twoZ_final * sizeof( fftw_complex ) );
	if ( !fftw_z_out) fftw_z_out = (fftw_complex*) malloc( p->twoZ_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_y_plan ) forw_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_z_plan ) forw_oneD_z_plan = fftw_plan_dft_1d( p->twoZ_final, fftw_z_in, fftw_z_out, FFTW_FORWARD, FFTW_ESTIMATE );

	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_z_plan ) back_oneD_z_plan = fftw_plan_dft_1d( p->twoZ_final, fftw_z_in, fftw_z_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	for ( z = 0 ; z < p->twoZ_final; z++ ) {
		for ( y = 0 ; y < p->twoY_final; y++ ) {
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_x_in[x][0] = fftw_3D_in[c][0][0][0];
				fftw_x_in[x][1] = fftw_3D_in[c][0][0][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][0][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][0][0][1] = fftw_x_out[x][1] / X_norm;
				fftw_x_in[x][0] = fftw_3D_in[c][0][1][0];
				fftw_x_in[x][1] = fftw_3D_in[c][0][1][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][1][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][0][1][1] = fftw_x_out[x][1] / X_norm;
				fftw_x_in[x][0] = fftw_3D_in[c][1][0][0];
				fftw_x_in[x][1] = fftw_3D_in[c][1][0][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][1][0][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][1][0][1] = fftw_x_out[x][1] / X_norm;
				fftw_x_in[x][0] = fftw_3D_in[c][1][1][0];
				fftw_x_in[x][1] = fftw_3D_in[c][1][1][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][1][1][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][1][1][1] = fftw_x_out[x][1] / X_norm;
			}
		}
	}

	for ( z = 0 ; z < p->twoZ_final; z++ ) {
		for ( x = 0 ; x < p->twoX_final; x++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_y_in[y][0] = fftw_3D_fft[c][0][0][0];
				fftw_y_in[y][1] = fftw_3D_fft[c][0][1][0];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][0][0] = fftw_y_out[y][0] / Y_norm;
				fftw_3D_fft[c][0][1][0] = fftw_y_out[y][1] / Y_norm;
				fftw_y_in[y][0] = fftw_3D_fft[c][0][0][1];
				fftw_y_in[y][1] = fftw_3D_fft[c][0][1][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][0][1] = fftw_y_out[y][0] / Y_norm;
				fftw_3D_fft[c][0][1][1] = fftw_y_out[y][1] / Y_norm;
				fftw_y_in[y][0] = fftw_3D_fft[c][1][0][0];
				fftw_y_in[y][1] = fftw_3D_fft[c][1][1][0];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][1][0][0] = fftw_y_out[y][0] / Y_norm;
				fftw_3D_fft[c][1][1][0] = fftw_y_out[y][1] / Y_norm;
				fftw_y_in[y][0] = fftw_3D_fft[c][1][0][1];
				fftw_y_in[y][1] = fftw_3D_fft[c][1][1][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 

			for ( y = 0 ; y < p->twoY_final; y++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][1][0][1] = fftw_y_out[y][0] / Y_norm;
				fftw_3D_fft[c][1][1][1] = fftw_y_out[y][1] / Y_norm;
			}
		}
	}

	for ( x = 0 ; x < p->twoX_final; x++ ) {
		for ( y = 0 ; y < p->twoY_final; y++ ) {
			for ( z = 0 ; z < p->twoZ_final; z++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_z_in[z][0] = fftw_3D_fft[c][0][0][0];
				fftw_z_in[z][1] = fftw_3D_fft[c][1][0][0];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 

			for ( z = 0 ; z < p->twoZ_final; z++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][0][0] = fftw_z_out[z][0] / Z_norm;
				fftw_3D_fft[c][1][0][0] = fftw_z_out[z][1] / Z_norm;
				fftw_z_in[z][0] = fftw_3D_fft[c][0][0][1];
				fftw_z_in[z][1] = fftw_3D_fft[c][1][0][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 

			for ( z = 0 ; z < p->twoZ_final; z++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][0][1] = fftw_z_out[z][0] / Z_norm;
				fftw_3D_fft[c][1][0][1] = fftw_z_out[z][1] / Z_norm;
				fftw_z_in[z][0] = fftw_3D_fft[c][0][1][0];
				fftw_z_in[z][1] = fftw_3D_fft[c][1][1][0];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 

			for ( z = 0 ; z < p->twoZ_final; z++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][1][0] = fftw_z_out[z][0] / Z_norm;
				fftw_3D_fft[c][1][1][0] = fftw_z_out[z][1] / Z_norm;
				fftw_z_in[z][0] = fftw_3D_fft[c][0][1][1];
				fftw_z_in[z][1] = fftw_3D_fft[c][1][1][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 

			for ( z = 0 ; z < p->twoZ_final; z++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][1][1] = fftw_z_out[z][0] / Z_norm;
				fftw_3D_fft[c][1][1][1] = fftw_z_out[z][1] / Z_norm;
			}
		}
	}

}

void	fftw_4D( fftw_hex* fftw_4D_in, fftw_hex* fftw_4D_fft, int sign, param_t *p )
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
	static	fftw_plan	forw_oneD_z_plan = NULL;
	static	fftw_plan	forw_oneD_t_plan = NULL;

	static	fftw_plan	back_oneD_x_plan = NULL;
	static	fftw_plan	back_oneD_y_plan = NULL;
	static	fftw_plan	back_oneD_z_plan = NULL;
	static	fftw_plan	back_oneD_t_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;
	double	Y_norm = (sign == FFTW_BACKWARD) ? ( p->twoY_final ) : 1.0;
	double	Z_norm = (sign == FFTW_BACKWARD) ? ( p->twoZ_final ) : 1.0;
	double	T_norm = (sign == FFTW_BACKWARD) ? ( p->twoT_final ) : 1.0;

	int 	x, y, z, t;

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
	if ( !forw_oneD_z_plan ) forw_oneD_z_plan = fftw_plan_dft_1d( p->twoZ_final, fftw_z_in, fftw_z_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_t_plan ) forw_oneD_t_plan = fftw_plan_dft_1d( p->twoT_final, fftw_t_in, fftw_t_out, FFTW_FORWARD, FFTW_ESTIMATE );

	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_z_plan ) back_oneD_z_plan = fftw_plan_dft_1d( p->twoZ_final, fftw_z_in, fftw_z_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_t_plan ) back_oneD_t_plan = fftw_plan_dft_1d( p->twoT_final, fftw_t_in, fftw_t_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	for ( t = 0 ; t < p->twoT_final; t++ ) {
		for ( z = 0 ; z < p->twoZ_final; z++ ) {
			for ( y = 0 ; y < p->twoY_final; y++ ) {
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_x_in[x][0] = fftw_4D_in[c][0][0][0][0];
					fftw_x_in[x][1] = fftw_4D_in[c][0][0][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][0][0][0][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_in[c][0][0][1][0];
					fftw_x_in[x][1] = fftw_4D_in[c][0][0][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][1][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][0][0][1][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_in[c][0][1][0][0];
					fftw_x_in[x][1] = fftw_4D_in[c][0][1][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][0][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][0][1][0][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_in[c][0][1][1][0];
					fftw_x_in[x][1] = fftw_4D_in[c][0][1][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][1][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][0][1][1][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_in[c][1][0][0][0];
					fftw_x_in[x][1] = fftw_4D_in[c][1][0][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][0][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][1][0][0][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_in[c][1][0][1][0];
					fftw_x_in[x][1] = fftw_4D_in[c][1][0][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][1][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][1][0][1][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_in[c][1][1][0][0];
					fftw_x_in[x][1] = fftw_4D_in[c][1][1][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][1][0][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][1][1][0][1] = fftw_x_out[x][1] / X_norm;
					fftw_x_in[x][0] = fftw_4D_in[c][1][1][1][0];
					fftw_x_in[x][1] = fftw_4D_in[c][1][1][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 
	
				for ( x = 0 ; x < p->twoX_final; x++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][1][1][0] = fftw_x_out[x][0] / X_norm;
					fftw_4D_fft[c][1][1][1][1] = fftw_x_out[x][1] / X_norm;
				}
			}
		}
	}

	for ( t = 0 ; t < p->twoT_final; t++ ) {
		for ( z = 0 ; z < p->twoZ_final; z++ ) {
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_y_in[y][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_y_in[y][1] = fftw_4D_fft[c][0][0][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][0][0][1][0] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][0][0][0][1];
					fftw_y_in[y][1] = fftw_4D_fft[c][0][0][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][1] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][0][0][1][1] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][0][1][0][0];
					fftw_y_in[y][1] = fftw_4D_fft[c][0][1][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][0][0] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][0][1][1][0] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][0][1][0][1];
					fftw_y_in[y][1] = fftw_4D_fft[c][0][1][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][0][1] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][0][1][1][1] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][1][0][0][0];
					fftw_y_in[y][1] = fftw_4D_fft[c][1][0][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][0][0] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][1][0][1][0] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][1][0][0][1];
					fftw_y_in[y][1] = fftw_4D_fft[c][1][0][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][0][1] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][1][0][1][1] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][1][1][0][0];
					fftw_y_in[y][1] = fftw_4D_fft[c][1][1][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][1][0][0] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][1][1][1][0] = fftw_y_out[y][1] / Y_norm;
					fftw_y_in[y][0] = fftw_4D_fft[c][1][1][0][1];
					fftw_y_in[y][1] = fftw_4D_fft[c][1][1][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_y_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_y_plan ); 
	
				for ( y = 0 ; y < p->twoY_final; y++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][1][0][1] = fftw_y_out[y][0] / Y_norm;
					fftw_4D_fft[c][1][1][1][1] = fftw_y_out[y][1] / Y_norm;
				}
			}
		}
	}

	for ( t = 0 ; t < p->twoT_final; t++ ) {
		for ( y = 0 ; y < p->twoY_final; y++ ) {
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_z_in[z][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_z_in[z][1] = fftw_4D_fft[c][0][1][0][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][0][1][0][0] = fftw_z_out[z][1] / Z_norm;
					fftw_z_in[z][0] = fftw_4D_fft[c][0][0][0][1];
					fftw_z_in[z][1] = fftw_4D_fft[c][0][1][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][1] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][0][1][0][1] = fftw_z_out[z][1] / Z_norm;
					fftw_z_in[z][0] = fftw_4D_fft[c][0][0][1][0];
					fftw_z_in[z][1] = fftw_4D_fft[c][0][1][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][1][0] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][0][1][1][0] = fftw_z_out[z][1] / Z_norm;
					fftw_z_in[z][0] = fftw_4D_fft[c][0][0][1][1];
					fftw_z_in[z][1] = fftw_4D_fft[c][0][1][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][1][1] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][0][1][1][1] = fftw_z_out[z][1] / Z_norm;
					fftw_z_in[z][0] = fftw_4D_fft[c][1][0][0][0];
					fftw_z_in[z][1] = fftw_4D_fft[c][1][1][0][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][0][0] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][1][1][0][0] = fftw_z_out[z][1] / Z_norm;
					fftw_z_in[z][0] = fftw_4D_fft[c][1][0][0][1];
					fftw_z_in[z][1] = fftw_4D_fft[c][1][1][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][0][1] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][1][1][0][1] = fftw_z_out[z][1] / Z_norm;
					fftw_z_in[z][0] = fftw_4D_fft[c][1][0][1][0];
					fftw_z_in[z][1] = fftw_4D_fft[c][1][1][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][1][0] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][1][1][1][0] = fftw_z_out[z][1] / Z_norm;
					fftw_z_in[z][0] = fftw_4D_fft[c][1][0][1][1];
					fftw_z_in[z][1] = fftw_4D_fft[c][1][1][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_z_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_z_plan ); 
	
				for ( z = 0 ; z < p->twoZ_final; z++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][1][0][1][1] = fftw_z_out[z][0] / Z_norm;
					fftw_4D_fft[c][1][1][1][1] = fftw_z_out[z][1] / Z_norm;
				}
			}
		}
	}

	for ( z = 0 ; z < p->twoZ_final; z++ ) {
		for ( y = 0 ; y < p->twoY_final; y++ ) {
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_t_in[t][0] = fftw_4D_fft[c][0][0][0][0];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][0][0][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][0] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][0][0][0] = fftw_t_out[t][1] / T_norm;
					fftw_t_in[t][0] = fftw_4D_fft[c][0][0][0][1];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][0][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][0][1] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][0][0][1] = fftw_t_out[t][1] / T_norm;
					fftw_t_in[t][0] = fftw_4D_fft[c][0][0][1][0];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][0][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][1][0] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][0][1][0] = fftw_t_out[t][1] / T_norm;
					fftw_t_in[t][0] = fftw_4D_fft[c][0][0][1][1];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][0][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][0][1][1] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][0][1][1] = fftw_t_out[t][1] / T_norm;
					fftw_t_in[t][0] = fftw_4D_fft[c][0][1][0][0];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][1][0][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][0][0] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][1][0][0] = fftw_t_out[t][1] / T_norm;
					fftw_t_in[t][0] = fftw_4D_fft[c][0][1][0][1];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][1][0][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][0][1] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][1][0][1] = fftw_t_out[t][1] / T_norm;
					fftw_t_in[t][0] = fftw_4D_fft[c][0][1][1][0];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][1][1][0];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][1][0] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][1][1][0] = fftw_t_out[t][1] / T_norm;
					fftw_t_in[t][0] = fftw_4D_fft[c][0][1][1][1];
					fftw_t_in[t][1] = fftw_4D_fft[c][1][1][1][1];
				}
	
				if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_t_plan ); 
				if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_t_plan ); 
	
				for ( t = 0 ; t < p->twoT_final; t++ ) {
					int	c = coord2( t, z, y, x, p );
					fftw_4D_fft[c][0][1][1][1] = fftw_t_out[t][0] / T_norm;
					fftw_4D_fft[c][1][1][1][1] = fftw_t_out[t][1] / T_norm;
				}
			}
		}
	}

}

