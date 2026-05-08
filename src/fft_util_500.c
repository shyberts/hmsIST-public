#include "util.h"
#include <math.h>
#include "fft_util.h"

static int	PRINT = 0;

void	f_cs50percent( fftw_complex *f, int whole )
{
	fftw_complex	help;

	int	i, half = whole / 2;

	for( i = 0; i< half ; i+= 1) {
		help[0] = f[i][0]; help[1] = f[i][1];
		f[i][0] = f[i+half][0]; f[i][1] = f[i+half][1];
		f[i+half][0] = help[0]; f[i+half][1] = help[1];
	}
}	
void	f_invert( fftw_complex *f, int whole )
{
	fftw_complex	help;

	int	i, half = whole / 2;

	for( i = 0; i< half ; i+= 1) {
		int k = whole - 1;
		help[0] = f[k-i][0]; help[1] = f[k-i][1];
		f[k-i][0] = f[i][0]; f[k-i][1] = f[i][1];
		f[i][0] = help[0]; f[i][1] = help[1];
	}
}	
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

void	printelement_1D( fftw_complex f ) {

	int	p ;

	for( p = 0 ; p < 2 ; p++ ) {
		fprintf( stderr, "%le ", f[p] );
	}
	fprintf( stderr, "\n\n" );
		
}

void	printelement_2D( fftw_quart f ) {

	int	p, q ;

	for( q = 0 ; q < 2 ; q++ ) for( p = 0 ; p < 2 ; p++ ) {
		fprintf( stderr, "%le ", f[q][p] );
	}
	fprintf( stderr, "\n\n" );
		
}

void	printelement_3D( fftw_oct f ) {

	int	p, q, r;

	for( r = 0 ; r < 2 ; r++ ) {
		for( q = 0 ; q < 2 ; q++ ) for( p = 0 ; p < 2 ; p++ ) {
			fprintf( stderr, "%le ", f[r][q][p] );
		}
		fprintf( stderr, "\n" );
	}
	fprintf( stderr, "\n" );
		
}

void	printelement_4D( fftw_hex f ) {

	int	p, q, r, s;

	for( s = 0 ; s < 2 ; s++ ) for( r = 0 ; r < 2 ; r++ ) {
		for( q = 0 ; q < 2 ; q++ ) for( p = 0 ; p < 2 ; p++ ) {
			fprintf( stderr, "%le ", f[s][r][q][p] );
		}
		fprintf( stderr, "\n" );
	}
	fprintf( stderr, "\n" );
}

void    set_fftw_1D_mod( double* fftd_1d_mod, float* fftd_1d_profile, param_t *p, sampling_t* s )
{
        deconv_t* d = p->deconv;
        header_t* h = p->Xheader;
        int     x;
        double  v;
        double  v_min = d->lvl;

//	fprintf( stderr, "p->X_final = %d\n", p->X_final );
        for ( x = 0 ; x < p->X_final ; x++ ) {


		if ( fftd_1d_profile == NULL ) {
                	double  t = x/h->sw + d->dw;
	                fftd_1d_mod[x] = v = cos( PI*d->J * t );
		}
		else {
			fftd_1d_mod[x] = v = fftd_1d_profile[x];
		}

                if ( -v_min <= v && v <= v_min  ) {
                        fftd_1d_mod[x] = 0.0;
                        s->missing.v[s->missing.n++] = x;
                }
//		fprintf( stderr, "%i %f\n", x, fftd_1d_mod[x] );
        }

}

void	fftw_1D_modify( fftw_complex* fftw_1D_data, double* modify, int sign, param_t *p )
{
	int	i;

	if ( sign == FFTW_FORWARD ) { 
		for ( i = 0 ; i < p->ft_end ; i++ ) modify[i] != 0.0 ? divS_1D( fftw_1D_data[i], modify[i] ) : setS_1D( fftw_1D_data[i], 0.0 );
	}
	if ( sign == FFTW_BACKWARD ) { 
		for ( i = 0 ; i < p->ft_end ; i++ ) modify[i] != 0.0 ? multS_1D( fftw_1D_data[i], modify[i] ) : setS_1D( fftw_1D_data[i], 0.0 );
	}
}

void	threshold_1D( fftw_complex* f, fftw_complex* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;

	static fftw_complex *xx = NULL;
	if ( !xx ) xx = (fftw_complex *) malloc ( p->twoX_final * sizeof(fftw_complex) );

	int	i, e;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if (p->method == 0 ) v = sqrt( f[i][0]*f[i][0] + f[i][1]*f[i][1] ) ;
		if (p->method == 1 ) v = sqrt( f[i][0]*f[i][0]  ) ;
		s = soft_threshold( v, t );

		if ( s == 0.0 ) {
			setS_1D( d[i], 0.0 );
		}
		else {
			d[i][0] = s/v * f[i][0];
			d[i][1] = s/v * f[i][1];
		}
	}

	for ( e = 0 ; e < p->xExt ; e++ ) {

		for ( i = 0 ; i < p->twoX_final ; i++ ) {
			xx[i][0] = 0.0;
			xx[i][1] = 0.0;
		}

		for ( i = 0 ; i < p->twoX_final ; i++ ) {
			xx[i][0] += 0.2500 * d[(i-1)%p->ft_end][0];
			xx[i][0] += 0.5000 * d[(i)%p->ft_end][0];
			xx[i][0] += 0.2500 * d[(i+1)%p->ft_end][0];

			xx[i][1] += 0.2500 * d[(i-1)%p->ft_end][1];
			xx[i][1] += 0.5000 * d[(i)%p->ft_end][1];
			xx[i][1] += 0.2500 * d[(i+1)%p->ft_end][1];
		}

		for ( i = 0 ; i < p->twoX_final ; i++ ) {
			d[i][0] = xx[i][0];
			d[i][1] = xx[i][1];
		}

	}

}

double	residual_1D( fftw_complex* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( f[i][0]*f[i][0] + f[i][1]*f[i][1] );
	}

	return( sqrt(residual) );

}

double	find_threshold_1D( fftw_complex* f, param_t *p )
{
	double	t[2];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 2 ; i++ ) t[i] = 0.0;

	if ( p->fft_partial ) {
		for ( i = 0 ; i < 1  ; i++ ) {
			if ( p->method == 0 ) if ( (v = sqrt( f[i][0]*f[i][0] + f[i][1]*f[i][1] ) ) > t[0] ) t[0] = v;
			if ( p->method == 1 ) if ( (v = sqrt( f[i][0]*f[i][0]  ) ) > t[0] ) t[0] = v;
		}
	}
	else {
		for ( i = 0 ; i < p->ft_end ; i++ ) {
			if ( p->method == 0 ) if ( (v = sqrt( f[i][0]*f[i][0] + f[i][1]*f[i][1] ) ) > t[0] ) t[0] = v;
			if ( p->method == 1 ) if ( (v = sqrt( f[i][0]*f[i][0]  ) ) > t[0] ) t[0] = v;
		}
	}

	return ( t[0] );
}

double	residual_2D( fftw_quart* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( f[i][0][0]*f[i][0][0] + f[i][1][0]*f[i][1][0] +
			      f[i][0][1]*f[i][0][1] + f[i][1][1]*f[i][1][1] ) ;
	}

	return( sqrt(residual) );

}

void	threshold_2D( fftw_quart* f, fftw_quart* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;

	static fftw_quart *xx = NULL;
	if ( !xx ) xx = (fftw_quart *) malloc ( p->twoX_final * sizeof(fftw_quart) );

	static fftw_quart *yy = NULL;
	if ( !yy ) yy = (fftw_quart *) malloc ( p->twoY_final * sizeof(fftw_quart) );

	int	i, e, x, y;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( p->method == 0 ) v = sqrt( f[i][0][0]*f[i][0][0] + f[i][1][0]*f[i][1][0] +
						f[i][0][1]*f[i][0][1] + f[i][1][1]*f[i][1][1] ) ;
		if ( p->method == 1 ) v = sqrt( f[i][0][0]*f[i][0][0] );
		s = soft_threshold( v, t );

		if ( s == 0.0 ) {
			setS_2D( d[i], 0.0 );
		}
		else {
			d[i][0][0] = s/v * f[i][0][0];
			d[i][1][0] = s/v * f[i][1][0];
			d[i][0][1] = s/v * f[i][0][1];
			d[i][1][1] = s/v * f[i][1][1];
		}
	}

}

double	find_threshold_2D( fftw_quart* f, param_t *p )
{
	double	t[4];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 4 ; i++ ) t[i] = 0.0;

	if ( p->fft_partial ) {
		for ( i = 0 ; i < p->twoX_final ; i++ ) {
			if ( p->method == 0 ) if ( (v = sqrt( f[i][0][0]*f[i][0][0] + f[i][1][0]*f[i][1][0] +
							f[i][0][1]*f[i][0][1] + f[i][1][1]*f[i][1][1]) ) > t[0] ) t[0] = v;
			if ( p->method == 1 ) if ( (v = sqrt( f[i][0][0]*f[i][0][0] ) ) > t[0] ) t[0] = v;
		}
	}
	else {
		for ( i = 0 ; i < p->ft_end ; i++ ) {
			if ( p->method == 0 ) if ( (v = sqrt( f[i][0][0]*f[i][0][0] + f[i][1][0]*f[i][1][0] +
							f[i][0][1]*f[i][0][1] + f[i][1][1]*f[i][1][1]) ) > t[0] ) t[0] = v;
			if ( p->method == 1 ) if ( (v = sqrt( f[i][0][0]*f[i][0][0] ) ) > t[0] ) t[0] = v;
		}
	}

	return ( t[0] );
}

#if(1)
double	residual_3D( fftw_oct* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( f[i][0][0][0]*f[i][0][0][0] + f[i][1][0][0]*f[i][1][0][0] +
			      f[i][0][1][0]*f[i][0][1][0] + f[i][1][1][0]*f[i][1][1][0] + 
			      f[i][0][0][1]*f[i][0][0][1] + f[i][1][0][1]*f[i][1][0][1] +
			      f[i][0][1][1]*f[i][0][1][1] + f[i][1][1][1]*f[i][1][1][1] ) ;
	}

	return( sqrt(residual) );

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

double	residual_4D( fftw_hex* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( f[i][0][0][0][0]*f[i][0][0][0][0] + f[i][1][0][0][0]*f[i][1][0][0][0] +
			      f[i][0][1][0][0]*f[i][0][1][0][0] + f[i][1][1][0][0]*f[i][1][1][0][0] ) ;
		residual += ( f[i][0][0][1][0]*f[i][0][0][1][0] + f[i][1][0][1][0]*f[i][1][0][1][0] +
			      f[i][0][1][1][0]*f[i][0][1][1][0] + f[i][1][1][1][0]*f[i][1][1][1][0] ) ;
		residual += ( f[i][0][0][0][1]*f[i][0][0][0][1] + f[i][1][0][0][1]*f[i][1][0][0][1] +
			      f[i][0][1][0][1]*f[i][0][1][0][1] + f[i][1][1][0][1]*f[i][1][1][0][1] ) ;
		residual += ( f[i][0][0][1][1]*f[i][0][0][1][1] + f[i][1][0][1][1]*f[i][1][0][1][1] +
			      f[i][0][1][1][1]*f[i][0][1][1][1] + f[i][1][1][1][1]*f[i][1][1][1][1] ) ;
	}

	return( sqrt(residual) );

}

double	find_threshold_3D( fftw_oct* f, param_t *p )
{
	double	t;
	double	v = 0.0;

	int	i;

	t = 0.0;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = sqrt( f[i][0][0][0]*f[i][0][0][0] + f[i][1][0][0]*f[i][1][0][0] +
			  f[i][0][1][0]*f[i][0][1][0] + f[i][1][1][0]*f[i][1][1][0] +
			  f[i][0][0][1]*f[i][0][0][1] + f[i][1][0][1]*f[i][1][0][1] +
			  f[i][0][1][1]*f[i][0][1][1] + f[i][1][1][1]*f[i][1][1][1] );
		if ( v > t ) t = v;
	}

	return ( t );
}
#endif

#if (0)
double	residual_3D( fftw_oct* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( f[i][0][0][0]*f[i][0][0][0] + f[i][1][0][0]*f[i][1][0][0] +
			      f[i][0][1][0]*f[i][0][1][0] + f[i][1][1][0]*f[i][1][1][0] ) ;
		residual += ( f[i][0][0][1]*f[i][0][0][1] + f[i][1][0][1]*f[i][1][0][1] +
			      f[i][0][1][1]*f[i][0][1][1] + f[i][1][1][1]*f[i][1][1][1] ) ;
	}

	return( sqrt(residual) );

}

void	threshold_3D( fftw_oct* f, fftw_oct* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;
	double  frac = 0.0;

	int	i;
        fprintf(stderr, "t = %lf \n", t );

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( p->method == 0 ) v = sqrt( f[i][0][0][0]*f[i][0][0][0] + f[i][1][0][0]*f[i][1][0][0] +
						f[i][0][1][0]*f[i][0][1][0] + f[i][1][1][0]*f[i][1][1][0] +
						f[i][0][0][1]*f[i][0][0][1] + f[i][1][0][1]*f[i][1][0][1] +
						f[i][0][1][1]*f[i][0][1][1] + f[i][1][1][1]*f[i][1][1][1] ) ;
		if ( p->method == 1 ) v = sqrt( f[i][0][0][0]*f[i][0][0][0] ) ;
		s = soft_threshold( v, t );

		frac = v == 0.0 ? 0.0 : s/v;
        if ( i== 0 ) fprintf(stderr, "s = %lf , v = %lf , frac = %lf\n", s, v, frac );


		if ( s == 0.0 ) {
			setS_3D( d[i], 0.0 );
		}
		else {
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
}

double	residual_4D( fftw_hex* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( 	f[i][0][0][0][0]*f[i][0][0][0][0] + f[i][1][0][0][0]*f[i][1][0][0][0] +
				f[i][0][1][0][0]*f[i][0][1][0][0] + f[i][1][1][0][0]*f[i][1][1][0][0] + 
				f[i][0][0][1][0]*f[i][0][0][1][0] + f[i][1][0][1][0]*f[i][1][0][1][0] +
				f[i][0][1][1][0]*f[i][0][1][1][0] + f[i][1][1][1][0]*f[i][1][1][1][0] + 
				f[i][0][0][0][1]*f[i][0][0][0][1] + f[i][1][0][0][1]*f[i][1][0][0][1] +
				f[i][0][1][0][1]*f[i][0][1][0][1] + f[i][1][1][0][1]*f[i][1][1][0][1] + 
		 		f[i][0][0][1][1]*f[i][0][0][1][1] + f[i][1][0][1][1]*f[i][1][0][1][1] +
		        	f[i][0][1][1][1]*f[i][0][1][1][1] + f[i][1][1][1][1]*f[i][1][1][1][1] ) ;
	}

	return( sqrt(residual) );
}

double	find_threshold_3D( fftw_oct* f, param_t *p )
{
	double	t[8];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 8 ; i++ ) t[i] = 0.0;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( p->method == 0 ) if ( (v = sqrt( f[i][0][0][0]*f[i][0][0][0] + f[i][1][0][0]*f[i][1][0][0] +
						f[i][0][1][0]*f[i][0][1][0] + f[i][1][1][0]*f[i][1][1][0] +
						f[i][0][0][1]*f[i][0][0][1] + f[i][1][0][1]*f[i][1][0][1] +
						f[i][0][1][1]*f[i][0][1][1] + f[i][1][1][1]*f[i][1][1][1]) ) > t[0] ) t[0] = v;
		if ( p->method == 1 ) if ( (v = sqrt( f[i][0][0][0]*f[i][0][0][0] ) ) > t[0] ) t[0] = v;
	}

	return ( t[0] );
}
#endif

void	threshold_4D( fftw_hex* f, fftw_hex* d, double t, param_t *p )
{
	double	v = 0.0;
	double	s = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( p->method == 0 ) v = sqrt( f[i][0][0][0][0]*f[i][0][0][0][0] + f[i][1][0][0][0]*f[i][1][0][0][0] +
						f[i][0][1][0][0]*f[i][0][1][0][0] + f[i][1][1][0][0]*f[i][1][1][0][0] +
						f[i][0][0][1][0]*f[i][0][0][1][0] + f[i][1][0][1][0]*f[i][1][0][1][0] +
						f[i][0][1][1][0]*f[i][0][1][1][0] + f[i][1][1][1][0]*f[i][1][1][1][0] +
						f[i][0][0][0][1]*f[i][0][0][0][1] + f[i][1][0][0][1]*f[i][1][0][0][1] +
						f[i][0][1][0][1]*f[i][0][1][0][1] + f[i][1][1][0][1]*f[i][1][1][0][1] +
						f[i][0][0][1][1]*f[i][0][0][1][1] + f[i][1][0][1][1]*f[i][1][0][1][1] +
						f[i][0][1][1][1]*f[i][0][1][1][1] + f[i][1][1][1][1]*f[i][1][1][1][1] ) ;
		if ( p->method == 1 ) v = sqrt( f[i][0][0][0][0]*f[i][0][0][0][0] ) ;
		s = soft_threshold( v, t );

		if ( s == 0.0 ) {
			setS_4D( d[i], 0.0 );
		}
		else {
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
}


double	find_threshold_4D( fftw_hex* f, param_t *p )
{
	double	t[8];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 8 ; i++ ) t[i] = 0.0;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		if ( p->method == 0 ) if ( (v = sqrt( f[i][0][0][0][0]*f[i][0][0][0][0] + f[i][1][0][0][0]*f[i][1][0][0][0] +
						f[i][0][1][0][0]*f[i][0][1][0][0] + f[i][1][1][0][0]*f[i][1][1][0][0] +
						f[i][0][0][1][0]*f[i][0][0][1][0] + f[i][1][0][1][0]*f[i][1][0][1][0] +
						f[i][0][1][1][0]*f[i][0][1][1][0] + f[i][1][1][1][0]*f[i][1][1][1][0] +
						f[i][0][0][0][1]*f[i][0][0][0][1] + f[i][1][0][0][1]*f[i][1][0][0][1] +
						f[i][0][1][0][1]*f[i][0][1][0][1] + f[i][1][1][0][1]*f[i][1][1][0][1] +
						f[i][0][0][1][1]*f[i][0][0][1][1] + f[i][1][0][1][1]*f[i][1][0][1][1] +
						f[i][0][1][1][1]*f[i][0][1][1][1] + f[i][1][1][1][1]*f[i][1][1][1][1]) ) > t[0] ) t[0] = v;
		if ( p->method == 1 ) if ( (v = sqrt( f[i][0][0][0][0]*f[i][0][0][0][0] ) ) > t[0] ) t[0] = v;
	}

	return ( t[0] );

}

void	copy_1D( fftw_complex* fftw_a, fftw_complex* fftw_b, param_t *p ) {

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		set_1D( fftw_a[i], fftw_b[i] );
	}
}

void	replaceV_1D( fftw_complex* fftw_a, fftw_complex* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p ) {
		
	int	i;
	int	x;
	fftw_complex	zero; setS_1D( zero, 0.0 );

	for ( i = 0 ; i < missing.n ; i++ ) {
		multS_1D( fftw_a[missing.v[i]], mult ); set_1D( fftw_a[missing.v[i]], fftw_b[missing.v[i]] ); 
	}

	for ( x = p->X_final ; x < p->twoX_final ; x++ ) {
		multS_1D( fftw_a[x], mult ); set_1D( fftw_b[x], reset_ZF ? zero : fftw_a[x] ); 
	}

}

void	reset_1D( fftw_complex* fftw_a, ivect_t missing, double mult, int reset_ZF, param_t *p ) {
		
	int	i;
	int	x;
	for ( i = 0 ; i < p->ft_end ; i++ ) multS_1D( fftw_a[i], mult );

	for ( i = 0 ; i < missing.n ; i++ ) setS_1D( fftw_a[missing.v[i]], 0.0 );

	if ( reset_ZF ) for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_1D( fftw_a[x], 0.0 );

}

void	copy_2D( fftw_quart* fftw_a, fftw_quart* fftw_b, param_t *p ) {

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		set_2D( fftw_a[i], fftw_b[i] );
	}
}

void	replaceV_2D( fftw_quart* fftw_a, fftw_quart* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p ) {
		
	int	i;
	int	c, x, y;
	fftw_quart	zero; setS_2D( zero, 0.0 );

	for ( i = 0 ; i < missing.n ; i++ ) {
		multS_2D( fftw_a[missing.v[i]], mult ); set_2D( fftw_a[missing.v[i]], fftw_b[missing.v[i]] ); 
	}

	for ( y = p->Y_final ; y < p->twoY_final ; y++ ) {
		for ( x = 0 ; x < p->twoX_final ; x++ ) {
			c = coord2( 0, 0, y, x, p );
			multS_2D( fftw_a[c], mult ); set_2D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
		}
	}

	for ( y = 0 ; y < p->Y_final ; y++ ) {
		for ( x = p->X_final ; x < p->twoX_final ; x++ ) {
			c = coord2( 0, 0, y, x, p );
			multS_2D( fftw_a[c], mult ); set_2D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
		}
	}

}

void	reset_2D( fftw_quart* fftw_a, ivect_t missing, double mult, int reset_ZF, param_t *p ) {
		
	int	i;
	int	x, y;
	fftw_quart	zero;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		multS_2D( fftw_a[i], mult );
	}

	for ( i = 0 ; i < missing.n ; i++ ) {
		setS_2D( fftw_a[missing.v[i]], 0.0 );
	}

	if ( reset_ZF ) {
		for ( y = 0 ; y < p->twoY_final ; y++ ) \
		for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_2D( fftw_a[coord2( 0, 0, y, x, p )], 0.0 );
		for ( x = 0 ; x < p->twoX_final ; x++ ) \
		for ( y = p->Y_final ; y < p->twoY_final ; y++ ) setS_2D( fftw_a[coord2( 0, 0, y, x, p )], 0.0 );
	}


}

void	copy_3D( fftw_oct* fftw_a, fftw_oct* fftw_b, param_t *p ) {

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		set_3D( fftw_a[i], fftw_b[i] );
	}
}

void	replaceV_3D( fftw_oct* fftw_a, fftw_oct* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p ) {
		
	int	i;
	int	c, x, y, z;
	fftw_oct	zero; setS_3D( zero, 0.0 );

	for ( i = 0 ; i < missing.n ; i++ ) {
		multS_3D( fftw_a[missing.v[i]], mult ); set_3D( fftw_a[missing.v[i]], fftw_b[missing.v[i]] ); 
	}

	for ( z = p->Z_final ; z < p->twoZ_final ; z++ ) {
		for ( y = 0 ; y < p->twoY_final ; y++ ) {
			for ( x = 0 ; x < p->twoX_final ; x++ ) {
				c = coord2( 0, z, y, x, p );
				multS_3D( fftw_a[c], mult ); set_3D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
			}
		}
	}

	for ( z = 0 ; z < p->Z_final ; z++ ) {
		for ( y = p->Y_final ; y < p->twoY_final ; y++ ) {
			for ( x = 0 ; x < p->twoX_final ; x++ ) {
				c = coord2( 0, z, y, x, p );
				multS_3D( fftw_a[c], mult ); set_3D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
			}
		}

		for ( y = 0 ; y < p->Y_final ; y++ ) {
			for ( x = p->X_final ; x < p->twoX_final ; x++ ) {
				c = coord2( 0, z, y, x, p );
				multS_3D( fftw_a[c], mult ); set_3D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
			}
		}
	}

}


void	reset_3D( fftw_oct* fftw_a, ivect_t missing, double mult, int reset_ZF, param_t *p  ) {
		
	int	i;

	int	x,y,z;

	for ( i = 0 ; i < p->ft_end ; i++ ) multS_3D( fftw_a[i], mult );

	for ( i = 0 ; i < missing.n ; i++ ) setS_3D( fftw_a[missing.v[i]], 0.0 );

	if ( reset_ZF ) {
		for ( z = 0 ; z < p->twoZ_final ; z++ ) for ( y = 0 ; y < p->twoY_final ; y++ ) \
		for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_3D( fftw_a[coord2( 0, z, y, x, p )], 0.0 );
		for ( x = 0 ; x < p->twoX_final ; x++ ) for ( z = 0 ; z < p->twoZ_final ; z++ ) \
		for ( y = p->Y_final ; y < p->twoY_final ; y++ ) setS_3D( fftw_a[coord2( 0, z, y, x, p )], 0.0 );
		for ( y = 0 ; y < p->twoY_final ; y++ ) for ( x = 0 ; x < p->twoX_final ; x++ ) \
		for ( z = p->Z_final ; z < p->twoZ_final ; z++ ) setS_3D( fftw_a[coord2( 0, z, y, x, p )], 0.0 );
	}
}

void	copy_4D( fftw_hex* fftw_a, fftw_hex* fftw_b, param_t *p ) {

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		set_4D( fftw_a[i], fftw_b[i] );
	}
}

void	replaceV_4D( fftw_hex* fftw_a, fftw_hex* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p ) {
		
	int	i;
	int	c, x, y, z, t;
	fftw_hex	zero; setS_4D( zero, 0.0 );

	for ( i = 0 ; i < missing.n ; i++ ) {
		multS_4D( fftw_a[missing.v[i]], mult ); set_4D( fftw_a[missing.v[i]], fftw_b[missing.v[i]] ); 
	}

	for ( t = p->T_final ; t < p->twoT_final ; t++ ){
		for ( z = 0 ; z < p->twoZ_final ; z++ ) {
			for ( y = 0 ; y < p->twoY_final ; y++ ) {
				for ( x = 0 ; x < p->twoX_final ; x++ ) {
					c = coord2( t, z, y, x, p );
					multS_4D( fftw_a[c], mult ); set_4D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
				}
			}
		}
	}

	for ( t = 0 ; t < p->T_final ; t++ ){
		for ( z = p->Z_final ; z < p->twoZ_final ; z++ ) {
			for ( y = 0 ; y < p->twoY_final ; y++ ) {
				for ( x = 0 ; x < p->twoX_final ; x++ ) {
					c = coord2( t, z, y, x, p );
					multS_4D( fftw_a[c], mult ); set_4D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
				}
			}
		}
	
		for ( z = 0 ; z < p->Z_final ; z++ ) {
			for ( y = p->Y_final ; y < p->twoY_final ; y++ ) {
				for ( x = 0 ; x < p->twoX_final ; x++ ) {
					c = coord2( t, z, y, x, p );
					multS_4D( fftw_a[c], mult ); set_4D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
				}
			}
	
			for ( y = 0 ; y < p->Y_final ; y++ ) {
				for ( x = p->X_final ; x < p->twoX_final ; x++ ) {
					c = coord2( t, z, y, x, p );
					multS_4D( fftw_a[c], mult ); set_4D( fftw_b[c], reset_ZF ? zero : fftw_a[c] );
				}
			}
		}
	}

}
void	reset_4D( fftw_hex* fftw_a, ivect_t missing, double mult, int reset_ZF, param_t *p  ) {
		
	int	i;

	int	x,y,z,t;

	for ( i = 0 ; i < p->ft_end ; i++ ) multS_4D( fftw_a[i], mult );

	for ( i = 0 ; i < missing.n ; i++ ) setS_4D( fftw_a[missing.v[i]], 0.0 );

	if ( reset_ZF ) {
		for ( t = 0 ; t < p->twoT_final ; t++ ) for ( z = 0 ; z < p->twoZ_final ; z++ ) for ( y = 0 ; y < p->twoY_final ; y++ ) \
		for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
		for ( x = 0 ; x < p->twoX_final ; x++ ) for ( t = 0 ; t < p->twoT_final ; t++ ) for ( z = 0 ; z < p->twoZ_final ; z++ ) \
		for ( y = p->Y_final ; y < p->twoY_final ; y++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
		for ( y = 0 ; y < p->twoY_final ; y++ ) for ( x = 0 ; x < p->twoX_final ; x++ ) for ( t = 0 ; t < p->twoT_final ; t++ ) \
		for ( z = p->Z_final ; z < p->twoZ_final ; z++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
		for ( z = 0 ; z < p->twoZ_final ; z++ ) for ( y = 0 ; y < p->twoY_final ; y++ ) for ( x = 0 ; x < p->twoX_final ; x++ ) \
		for ( t = p->T_final ; t < p->twoT_final ; t++ ) setS_4D( fftw_a[coord2( t, z, y, x, p )], 0.0 );
	}


}

#if(0)
#include "util.h"

#define	twoPI	6.2831853070
#define	PI	3.1415926535
#define	PI_2	1.5707963268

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

	fftw_complex	*dd = NULL;

	int	i;

	dd = (fftw_complex*) malloc (  p->ft_end * sizeof(fftw_complex) );

	switch (p->method) {
		case 0 : /* magnetude */ {

			for ( i = 0 ; i < p->ft_end ; i++ ) {
				v = sqrt( f[i][0]*f[i][0] + f[i][1]*f[i][1] ) ;
				s = soft_threshold( v, t );

				d[i][0] = s/v * f[i][0];
				d[i][1] = s/v * f[i][1];
			}
		} break;
		case 1 : /* real absolute */ {

			for ( i = 0 ; i < p->ft_end ; i++ ) {
				v = sqrt( f[i][0]*f[i][0] ) ;
				s = soft_threshold( v, t );

				d[i][0] = s/v * f[i][0];
				d[i][1] = s/v * f[i][1];
			}
		} break;
	}

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		dd[i][0] = 0.0;
		dd[i][0] += d[(i-1)%p->ft_end][0] * 0.25;
		dd[i][0] += d[(i)%p->ft_end][0] * 0.5;
		dd[i][0] += d[(i+1)%p->ft_end][0] * 0.25;
		dd[i][1] = 0.0;
		dd[i][1] += d[(i-1)%p->ft_end][1] * 0.25;
		dd[i][1] += d[(i)%p->ft_end][1] * 0.5;
		dd[i][1] += d[(i+1)%p->ft_end][1] * 0.25;
	}

	for ( i = 0 ; i < p->ft_end ; i++ ) { d[i][0] = dd[i][0]; d[i][1] = dd[i][1]; }

	free( dd );

}

double	residual_1D( fftw_complex* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( f[i][0]*f[i][0] + f[i][1]*f[i][1] );
	}

	return( sqrt(residual) );

}

double	find_threshold_1D( fftw_complex* f, param_t *p )
{
	double	t[2];
	double	v = 0.0;

	int	i;

	for ( i = 0 ; i < 2 ; i++ ) t[i] = 0.0;

	switch (p->method) {
		case 0 : /* magnetude */ {

			for ( i = 0 ; i < p->ft_end ; i++ ) {
				if ( (v = sqrt( f[i][0]*f[i][0] + f[i][1]*f[i][1] ) ) > t[0] ) t[0] = v;
			}
		} break;
		case 1 : /* magnetude */ {

			for ( i = 0 ; i < p->ft_end ; i++ ) {
				if ( (v = sqrt( f[i][0]*f[i][0] ) ) > t[0] ) t[0] = v;
			}
		} break;
	}

	return ( t[0] );
}

double	residual_2D( fftw_quart* f, param_t *p ) {

	double	residual = 0.0;

	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		residual += ( f[i][0][0]*f[i][0][0] + f[i][1][0]*f[i][1][0] +
			      f[i][0][1]*f[i][0][1] + f[i][1][1]*f[i][1][1] ) ;
	}

	return( sqrt(residual) );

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
	for ( i = 0 ; i < p->ft_end ; i++ ) multS_1D( fftw_a[i], mult );

	for ( i = 0 ; i < missing.n ; i++ ) setS_1D( fftw_a[missing.v[i]], 0.0 );

	if ( p->ve ) {
		for ( i = 0 ; i < missing.n ; i++ ) setS_1D( fftw_a[(p->twoX_final - missing.v[i]) % p->twoX_final], 0.0 );
	}
	else {
		for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_1D( fftw_a[x], 0.0 );
	}
}

void	reset_2D( fftw_quart* fftw_a, ivect_t missing, double mult, param_t *p ) {
		
	int	i;
	int	x, y;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		multS_2D( fftw_a[i], mult );
	}

	for ( i = 0 ; i < missing.n ; i++ ) {
		setS_2D( fftw_a[missing.v[i]], 0.0 );
	}

	for ( y = p->Y_final ; y < p->twoY_final ; y++ ) {
		for ( x = 0 ; x < p->twoX_final ; x++ ) setS_2D( fftw_a[coord2( 0, 0, y, x, p )], 0.0 );
	}

	for ( y = 0 ; y < p->Y_final ; y++ ) {
		for ( x = p->X_final ; x < p->twoX_final ; x++ ) setS_2D( fftw_a[coord2( 0, 0, y, x, p )], 0.0 );
	}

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

void	set_fftw_1D_mod( double* fftd_1d_mod, param_t *p, sampling_t* s )
{
	deconv_t* d = p->deconv;
	header_t* h = p->Xheader;
	int     x;
	double	v;
	double	v_min = d->lvl;

	for ( x = 0 ; x < p->X_final ; x++ ) {
		double	t = x/h->sw + d->dw;

		fftd_1d_mod[x] = v = cos( PI*d->J * t ); 

		if ( -v_min <= v && v <= v_min  ) {
			fftd_1d_mod[x] = 0.0;
			s->missing.v[s->missing.n++] = x;
		}
	}
	
}

#endif
