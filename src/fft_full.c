#include "util.h"
#include "fft_util.h"
#include "fft_partialI.h"
#include "fft_full.h"

void	fftw_1D( fftw_complex* fftw_1D_in, fftw_complex* fftw_1D_fft, int sign, param_t *p )
{
	static	fftw_complex	*fftw_in = NULL;
	static	fftw_complex	*fftw_out = NULL;

	static	fftw_plan	forw_oneD_plan = NULL;
	static	fftw_plan	back_oneD_plan = NULL;

	double	X_norm = (sign == FFTW_BACKWARD) ? ( p->twoX_final ) : 1.0;

	int 	x;

	if ( p->fft_partial ) {
		fftw_1D_fixI_X( fftw_1D_in, fftw_1D_fft, p->fixX, sign, p );
		return;
	}

	if ( !fftw_in ) fftw_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_out) fftw_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_plan ) forw_oneD_plan = fftw_plan_dft_1d( p->twoX_final, fftw_in, fftw_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !back_oneD_plan ) back_oneD_plan = fftw_plan_dft_1d( p->twoX_final, fftw_in, fftw_out, FFTW_BACKWARD, FFTW_ESTIMATE );

	for ( x = 0 ; x < p->twoX_final ; x++ ) {
		fftw_in[x][0] = fftw_1D_in[x][0];
		fftw_in[x][1] = fftw_1D_in[x][1];
	}

	if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_plan ); 
	if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_plan ); 

	for ( x = 0 ; x < p->twoX_final ; x++ ) {
		fftw_1D_fft[x][0] = fftw_out[x][0] / X_norm;
		fftw_1D_fft[x][1] = fftw_out[x][1] / X_norm;
	}

}

void	fftw_2D( fftw_quart* fftw_2D_in, fftw_quart* fftw_2D_fft, int sign, param_t *p )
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

	p->fft_partial = 0;
	
	if ( p->fft_partial ) {
		fftw_2D_fixI_Y( fftw_2D_in, fftw_2D_fft, p->fixY, sign, p );
		return;
	}


	if ( !fftw_x_in ) fftw_x_in  = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_x_out) fftw_x_out = (fftw_complex*) malloc( p->twoX_final * sizeof( fftw_complex ) );
	if ( !fftw_y_in ) fftw_y_in  = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );
	if ( !fftw_y_out) fftw_y_out = (fftw_complex*) malloc( p->twoY_final * sizeof( fftw_complex ) );

	if ( !forw_oneD_x_plan ) forw_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_FORWARD, FFTW_ESTIMATE );
	if ( !forw_oneD_y_plan ) forw_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_FORWARD, FFTW_ESTIMATE );

	if ( !back_oneD_x_plan ) back_oneD_x_plan = fftw_plan_dft_1d( p->twoX_final, fftw_x_in, fftw_x_out, FFTW_BACKWARD, FFTW_ESTIMATE );
	if ( !back_oneD_y_plan ) back_oneD_y_plan = fftw_plan_dft_1d( p->twoY_final, fftw_y_in, fftw_y_out, FFTW_BACKWARD, FFTW_ESTIMATE );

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

	if ( p->fft_partial ) {
		fftw_3D_fixI_Z( fftw_3D_in, fftw_3D_fft, p->fixZ, sign, p );
		return;
	}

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

	fprintf( stderr, "step 1\n");
	for ( z = 0 ; z < p->twoZ_final; z++ ) {
		fprintf( stderr, "z/twoZ_final = %d/%d\n", z, p->twoZ_final);
		for ( y = 0 ; y < p->twoY_final; y++ ) {
	if ( z == 162 ) fprintf( stderr, "step a  y/twoY_final = %d/%d\n", y, p->twoY_final);
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
	if ( z == 162 ) fprintf( stderr, "c = %d  x/twoX_final = %d/%d\n", c, x, p->twoX_final);
				fftw_x_in[x][0] = fftw_3D_in[c][0][0][0];
				fftw_x_in[x][1] = fftw_3D_in[c][0][0][1];
			}

//	fprintf( stderr, "step a2\n");
			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

//	fprintf( stderr, "step b\n");
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][0][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][0][0][1] = fftw_x_out[x][1] / X_norm;
				fftw_x_in[x][0] = fftw_3D_in[c][0][1][0];
				fftw_x_in[x][1] = fftw_3D_in[c][0][1][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

//	fprintf( stderr, "step c\n");
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][0][1][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][0][1][1] = fftw_x_out[x][1] / X_norm;
				fftw_x_in[x][0] = fftw_3D_in[c][1][0][0];
				fftw_x_in[x][1] = fftw_3D_in[c][1][0][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

//	fprintf( stderr, "step d\n");
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][1][0][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][1][0][1] = fftw_x_out[x][1] / X_norm;
				fftw_x_in[x][0] = fftw_3D_in[c][1][1][0];
				fftw_x_in[x][1] = fftw_3D_in[c][1][1][1];
			}

			if ( sign == FFTW_FORWARD ) fftw_execute( forw_oneD_x_plan ); 
			if ( sign == FFTW_BACKWARD ) fftw_execute( back_oneD_x_plan ); 

//	fprintf( stderr, "step e\n");
			for ( x = 0 ; x < p->twoX_final; x++ ) {
				int	c = coord2( 0, z, y, x, p );
				fftw_3D_fft[c][1][1][0] = fftw_x_out[x][0] / X_norm;
				fftw_3D_fft[c][1][1][1] = fftw_x_out[x][1] / X_norm;
			}
		}
	}

	fprintf( stderr, "step 2\n");
	for ( z = 0 ; z < p->twoZ_final; z++ ) {
		fprintf( stderr, "z/twoZ_final = %d/%d\n", z, p->twoZ_final);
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

	fprintf( stderr, "step 3\n");
	for ( x = 0 ; x < p->twoX_final; x++ ) {
		fprintf( stderr, "x/twoX_final = %d/%d\n", x, p->twoX_final);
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
	fprintf( stderr, "step 4\n");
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

	if ( p->fft_partial ) {
		fftw_4D_fixI_ZT( fftw_4D_in, fftw_4D_fft, p->fixZ, p->fixT, sign, p );
		return;
	}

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

