#include "util.h"

int     CmpInt( const void *a, const void *b )
{
        int  *la = (int*) a;
        int  *lb = (int*) b;
/**/
        if (*la > *lb) return(  1 );
        return( -1 );
}

int     CmpDouble( const void *a, const void *b )
{
        double  *la = (double*) a;
        double  *lb = (double*) b;
/**/
        if (*la > *lb) return(  1 );
        return( -1 );
}


long	double	median( int n, double* v )
{
	int	i;
	long	double	r = 0.0;

	qsort( (void*) v, n, sizeof(double), CmpDouble );

	for( i = 0 ; i < (n-1) ; i++ ) r += v[i];
	return( r );
}

int	coord1( int t, int z, int y, int x, param_t *p )
{
	return( (((t)*p->Z_final + z)*p->Y_final + y)*p->X_final + x );
} 

int	xloc1( int d, param_t *p )
{
	return( d % p->X_final );
}

int	yloc1( int d, param_t *p )
{
	int	v = d / p->X_final;
	return( v % p->Y_final );
}

int	zloc1( int d, param_t *p )
{
	int	v = d / p->X_final;
	int	u = v / p->Y_final;
	return( u % p->Z_final );
}

int	tloc1( int d, param_t *p )
{
	int	v = d / p->X_final;
	int	u = v / p->Y_final;
	int	w = u / p->Z_final;
	return( w % p->T_final );
}

int	uloc1( int d, param_t *p )
{
	int	v = d / p->X_final;
	int	u = v / p->Y_final;
	int	w = u / p->Z_final;
	int	x = w / p->Z_final;
	return( x % p->U_final );
}
int	coord2( int t, int z, int y, int x, param_t *p )
{
	return( (((t)*p->twoZ_final + z)*p->twoY_final + y)*p->twoX_final + x );
} 

long	coord1_32( int u, int t, int z, int y, int x, param_t *p )
{
	return( ((((u)*p->T_final + t)*p->Z_final + z)*p->Y_final + y)*p->X_final + x );
} 

long	coord2_32( int u, int t, int z, int y, int x, param_t *p )
{
	return( ((((u)*p->twoT_final + t)*p->twoZ_final + z)*p->twoY_final + y)*p->twoX_final + x );
} 

int	xloc2( int d, param_t *p )
{
	return( d % p->twoX_final );
}

int	yloc2( int d, param_t *p )
{
	int	v = d / p->twoX_final;
	return( v % p->twoY_final );
}

int	zloc2( int d, param_t *p )
{
	int	v = d / p->twoX_final;
	int	u = v / p->twoY_final;
	return( u % p->twoZ_final );
}

int	tloc2( int d, param_t *p )
{
	int	v = d / p->twoX_final;
	int	u = v / p->twoY_final;
	int	w = u / p->twoZ_final;
	return( w % p->twoT_final );
}

int	uloc2( int d, param_t *p )
{
	int	v = d / p->twoX_final;
	int	u = v / p->twoY_final;
	int	w = u / p->twoZ_final;
	int	x = w / p->twoT_final;
	return( x % p->twoU_final );
}

void	set_1D( fftw_complex a, fftw_complex b )
{
	b[0] = a[0];
	b[1] = a[1];
}

void	setcnj_1D( fftw_complex a, fftw_complex b )
{
	b[0] = a[0];
	b[1] = -a[1];
}


void	set_2D( fftw_quart a, fftw_quart b )
{
	b[0][0] = a[0][0];
	b[1][0] = a[1][0];
	b[0][1] = a[0][1];
	b[1][1] = a[1][1];
}

void	print_3D( fftw_oct a )
{
	fprintf( stderr,"%f ", (float) a[0][0][0] );
	fprintf( stderr,"%f ", (float) a[1][0][0] );
	fprintf( stderr,"%f ", (float) a[0][1][0] );
	fprintf( stderr,"%f ", (float) a[1][1][0] );
	fprintf( stderr,"%f ", (float) a[0][0][1] );
	fprintf( stderr,"%f ", (float) a[1][0][1] );
	fprintf( stderr,"%f ", (float) a[0][1][1] );
	fprintf( stderr,"%f\n", (float) a[1][1][1] );
}

void	set_3D( fftw_oct a, fftw_oct b )
{
	b[0][0][0] = a[0][0][0];
	b[1][0][0] = a[1][0][0];
	b[0][1][0] = a[0][1][0];
	b[1][1][0] = a[1][1][0];
	b[0][0][1] = a[0][0][1];
	b[1][0][1] = a[1][0][1];
	b[0][1][1] = a[0][1][1];
	b[1][1][1] = a[1][1][1];
}

void	set_4D( fftw_hex a, fftw_hex b )
{
	b[0][0][0][0] = a[0][0][0][0];
	b[1][0][0][0] = a[1][0][0][0];
	b[0][1][0][0] = a[0][1][0][0];
	b[1][1][0][0] = a[1][1][0][0];
	b[0][0][1][0] = a[0][0][1][0];
	b[1][0][1][0] = a[1][0][1][0];
	b[0][1][1][0] = a[0][1][1][0];
	b[1][1][1][0] = a[1][1][1][0];
	b[0][0][0][1] = a[0][0][0][1];
	b[1][0][0][1] = a[1][0][0][1];
	b[0][1][0][1] = a[0][1][0][1];
	b[1][1][0][1] = a[1][1][0][1];
	b[0][0][1][1] = a[0][0][1][1];
	b[1][0][1][1] = a[1][0][1][1];
	b[0][1][1][1] = a[0][1][1][1];
	b[1][1][1][1] = a[1][1][1][1];
}

void	set_5D( fftw_b32 a, fftw_b32 b )
{
	b[0][0][0][0][0] = a[0][0][0][0][0];
	b[1][0][0][0][0] = a[1][0][0][0][0];
	b[0][1][0][0][0] = a[0][1][0][0][0];
	b[1][1][0][0][0] = a[1][1][0][0][0];
	b[0][0][1][0][0] = a[0][0][1][0][0];
	b[1][0][1][0][0] = a[1][0][1][0][0];
	b[0][1][1][0][0] = a[0][1][1][0][0];
	b[1][1][1][0][0] = a[1][1][1][0][0];
	b[0][0][0][1][0] = a[0][0][0][1][0];
	b[1][0][0][1][0] = a[1][0][0][1][0];
	b[0][1][0][1][0] = a[0][1][0][1][0];
	b[1][1][0][1][0] = a[1][1][0][1][0];
	b[0][0][1][1][0] = a[0][0][1][1][0];
	b[1][0][1][1][0] = a[1][0][1][1][0];
	b[0][1][1][1][0] = a[0][1][1][1][0];
	b[1][1][1][1][0] = a[1][1][1][1][0];
	b[0][0][0][0][1] = a[0][0][0][0][1];
	b[1][0][0][0][1] = a[1][0][0][0][1];
	b[0][1][0][0][1] = a[0][1][0][0][1];
	b[1][1][0][0][1] = a[1][1][0][0][1];
	b[0][0][1][0][1] = a[0][0][1][0][1];
	b[1][0][1][0][1] = a[1][0][1][0][1];
	b[0][1][1][0][1] = a[0][1][1][0][1];
	b[1][1][1][0][1] = a[1][1][1][0][1];
	b[0][0][0][1][1] = a[0][0][0][1][1];
	b[1][0][0][1][1] = a[1][0][0][1][1];
	b[0][1][0][1][1] = a[0][1][0][1][1];
	b[1][1][0][1][1] = a[1][1][0][1][1];
	b[0][0][1][1][1] = a[0][0][1][1][1];
	b[1][0][1][1][1] = a[1][0][1][1][1];
	b[0][1][1][1][1] = a[0][1][1][1][1];
	b[1][1][1][1][1] = a[1][1][1][1][1];
}

void	setS_1D( fftw_complex b, double v )
{
	b[0] = v;
	b[1] = v;
}

void	setS_2D( fftw_quart b, double v )
{
	b[0][0] = v;
	b[1][0] = v;
	b[0][1] = v;
	b[1][1] = v;
}

void	setS_3D( fftw_oct b, double v )
{
	b[0][0][0] = v; b[1][0][0] = v;
	b[0][1][0] = v; b[1][1][0] = v;
	b[0][0][1] = v; b[1][0][1] = v;
	b[0][1][1] = v; b[1][1][1] = v;
}

void	setS_4D( fftw_hex b, double v )
{
	b[0][0][0][0] = v; b[1][0][0][0] = v; b[0][1][0][0] = v; b[1][1][0][0] = v;
	b[0][0][1][0] = v; b[1][0][1][0] = v; b[0][1][1][0] = v; b[1][1][1][0] = v;
	b[0][0][0][1] = v; b[1][0][0][1] = v; b[0][1][0][1] = v; b[1][1][0][1] = v;
	b[0][0][1][1] = v; b[1][0][1][1] = v; b[0][1][1][1] = v; b[1][1][1][1] = v;
}

void	setS_5D( fftw_b32 b, double v )
{
	b[0][0][0][0][0] = v; b[1][0][0][0][0] = v; b[0][1][0][0][0] = v; b[1][1][0][0][0] = v;
	b[0][0][1][0][0] = v; b[1][0][1][0][0] = v; b[0][1][1][0][0] = v; b[1][1][1][0][0] = v;
	b[0][0][0][1][0] = v; b[1][0][0][1][0] = v; b[0][1][0][1][0] = v; b[1][1][0][1][0] = v;
	b[0][0][1][1][0] = v; b[1][0][1][1][0] = v; b[0][1][1][1][0] = v; b[1][1][1][1][0] = v;
	b[0][0][0][0][1] = v; b[1][0][0][0][1] = v; b[0][1][0][0][1] = v; b[1][1][0][0][1] = v;
	b[0][0][1][0][1] = v; b[1][0][1][0][1] = v; b[0][1][1][0][1] = v; b[1][1][1][0][1] = v;
	b[0][0][0][1][1] = v; b[1][0][0][1][1] = v; b[0][1][0][1][1] = v; b[1][1][0][1][1] = v;
	b[0][0][1][1][1] = v; b[1][0][1][1][1] = v; b[0][1][1][1][1] = v; b[1][1][1][1][1] = v;
}

void	multS_1D( fftw_complex b, double v )
{
	b[0] *= v;
	b[1] *= v;
}

void	multS_2D( fftw_quart b, double v )
{
	b[0][0] *= v;
	b[1][0] *= v;
	b[0][1] *= v;
	b[1][1] *= v;
}

void	multS_3D( fftw_oct b, double v )
{
	b[0][0][0] *= v; b[1][0][0] *= v;
	b[0][1][0] *= v; b[1][1][0] *= v;
	b[0][0][1] *= v; b[1][0][1] *= v;
	b[0][1][1] *= v; b[1][1][1] *= v;
}

void	multS_4D( fftw_hex b, double v )
{
	b[0][0][0][0] *= v; b[1][0][0][0] *= v; b[0][1][0][0] *= v; b[1][1][0][0] *= v;
	b[0][0][1][0] *= v; b[1][0][1][0] *= v; b[0][1][1][0] *= v; b[1][1][1][0] *= v;
	b[0][0][0][1] *= v; b[1][0][0][1] *= v; b[0][1][0][1] *= v; b[1][1][0][1] *= v;
	b[0][0][1][1] *= v; b[1][0][1][1] *= v; b[0][1][1][1] *= v; b[1][1][1][1] *= v;
}

void	divS_1D( fftw_complex b, double v )
{
	b[0] /= v;
	b[1] /= v;
}

void	divS_2D( fftw_quart b, double v )
{
	b[0][0] /= v;
	b[1][0] /= v;
	b[0][1] /= v;
	b[1][1] /= v;
}

void	divS_3D( fftw_oct b, double v )
{
	b[0][0][0] /= v; b[1][0][0] /= v;
	b[0][1][0] /= v; b[1][1][0] /= v;
	b[0][0][1] /= v; b[1][0][1] /= v;
	b[0][1][1] /= v; b[1][1][1] /= v;
}

void	divS_4D( fftw_hex b, double v )
{
	b[0][0][0][0] /= v; b[1][0][0][0] /= v; b[0][1][0][0] /= v; b[1][1][0][0] /= v;
	b[0][0][1][0] /= v; b[1][0][1][0] /= v; b[0][1][1][0] /= v; b[1][1][1][0] /= v;
	b[0][0][0][1] /= v; b[1][0][0][1] /= v; b[0][1][0][1] /= v; b[1][1][0][1] /= v;
	b[0][0][1][1] /= v; b[1][0][1][1] /= v; b[0][1][1][1] /= v; b[1][1][1][1] /= v;
}

void	multVS_1D( fftw_complex* a, double v, param_t *p )
{
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		a[i][0] *= v;
		a[i][1] *= v;
	}
}
  
void	subV_1D( fftw_complex* a, fftw_complex* b, param_t *p )
{
	double	v;
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0] - b[i][0]; b[i][0] = v;
		v = a[i][1] - b[i][1]; b[i][1] = v;
	}
}
  
void	subV_2D( fftw_quart* a, fftw_quart* b, param_t *p )
{
	double	v;
	int	i;

	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0][0] - b[i][0][0]; b[i][0][0] = v;
		v = a[i][1][0] - b[i][1][0]; b[i][1][0] = v;
		v = a[i][0][1] - b[i][0][1]; b[i][0][1] = v;
		v = a[i][1][1] - b[i][1][1]; b[i][1][1] = v;
	}
}

void	subV_3D( fftw_oct* a, fftw_oct* b, param_t *p )
{
	double	v;
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0][0][0] - b[i][0][0][0]; b[i][0][0][0] = v;
		v = a[i][1][0][0] - b[i][1][0][0]; b[i][1][0][0] = v;
		v = a[i][0][1][0] - b[i][0][1][0]; b[i][0][1][0] = v;
		v = a[i][1][1][0] - b[i][1][1][0]; b[i][1][1][0] = v;
		v = a[i][0][0][1] - b[i][0][0][1]; b[i][0][0][1] = v;
		v = a[i][1][0][1] - b[i][1][0][1]; b[i][1][0][1] = v;
		v = a[i][0][1][1] - b[i][0][1][1]; b[i][0][1][1] = v;
		v = a[i][1][1][1] - b[i][1][1][1]; b[i][1][1][1] = v;
	}
}

void	subV_4D( fftw_hex* a, fftw_hex* b, param_t *p )
{
	double	v;
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0][0][0][0] - b[i][0][0][0][0]; b[i][0][0][0][0] = v;
		v = a[i][1][0][0][0] - b[i][1][0][0][0]; b[i][1][0][0][0] = v;
		v = a[i][0][1][0][0] - b[i][0][1][0][0]; b[i][0][1][0][0] = v;
		v = a[i][1][1][0][0] - b[i][1][1][0][0]; b[i][1][1][0][0] = v;
		v = a[i][0][0][1][0] - b[i][0][0][1][0]; b[i][0][0][1][0] = v;
		v = a[i][1][0][1][0] - b[i][1][0][1][0]; b[i][1][0][1][0] = v;
		v = a[i][0][1][1][0] - b[i][0][1][1][0]; b[i][0][1][1][0] = v;
		v = a[i][1][1][1][0] - b[i][1][1][1][0]; b[i][1][1][1][0] = v;
		v = a[i][0][0][0][1] - b[i][0][0][0][1]; b[i][0][0][0][1] = v;
		v = a[i][1][0][0][1] - b[i][1][0][0][1]; b[i][1][0][0][1] = v;
		v = a[i][0][1][0][1] - b[i][0][1][0][1]; b[i][0][1][0][1] = v;
		v = a[i][1][1][0][1] - b[i][1][1][0][1]; b[i][1][1][0][1] = v;
		v = a[i][0][0][1][1] - b[i][0][0][1][1]; b[i][0][0][1][1] = v;
		v = a[i][1][0][1][1] - b[i][1][0][1][1]; b[i][1][0][1][1] = v;
		v = a[i][0][1][1][1] - b[i][0][1][1][1]; b[i][0][1][1][1] = v;
		v = a[i][1][1][1][1] - b[i][1][1][1][1]; b[i][1][1][1][1] = v;
	}
}

void	addV_1D( fftw_complex* a, fftw_complex* b, param_t *p )
{
	double	v;
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0] + b[i][0]; b[i][0] = v;
		v = a[i][1] + b[i][1]; b[i][1] = v;
	}
}

void	addV_2D( fftw_quart* a, fftw_quart* b, param_t *p )
{
	double	v;
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0][0] + b[i][0][0]; b[i][0][0] = v;
		v = a[i][1][0] + b[i][1][0]; b[i][1][0] = v;
		v = a[i][0][1] + b[i][0][1]; b[i][0][1] = v;
		v = a[i][1][1] + b[i][1][1]; b[i][1][1] = v;
	}
}

void	addV_3D( fftw_oct* a, fftw_oct* b, param_t *p )
{
	double	v;
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0][0][0] + b[i][0][0][0]; b[i][0][0][0] = v;
		v = a[i][1][0][0] + b[i][1][0][0]; b[i][1][0][0] = v;
		v = a[i][0][1][0] + b[i][0][1][0]; b[i][0][1][0] = v;
		v = a[i][1][1][0] + b[i][1][1][0]; b[i][1][1][0] = v;
		v = a[i][0][0][1] + b[i][0][0][1]; b[i][0][0][1] = v;
		v = a[i][1][0][1] + b[i][1][0][1]; b[i][1][0][1] = v;
		v = a[i][0][1][1] + b[i][0][1][1]; b[i][0][1][1] = v;
		v = a[i][1][1][1] + b[i][1][1][1]; b[i][1][1][1] = v;
	}
}

void	addV_4D( fftw_hex* a, fftw_hex* b, param_t *p )
{
	double	v;
	int	i;
	for ( i = 0 ; i < p->ft_end ; i++ ) {
		v = a[i][0][0][0][0] + b[i][0][0][0][0]; b[i][0][0][0][0] = v;
		v = a[i][1][0][0][0] + b[i][1][0][0][0]; b[i][1][0][0][0] = v;
		v = a[i][0][1][0][0] + b[i][0][1][0][0]; b[i][0][1][0][0] = v;
		v = a[i][1][1][0][0] + b[i][1][1][0][0]; b[i][1][1][0][0] = v;
		v = a[i][0][0][1][0] + b[i][0][0][1][0]; b[i][0][0][1][0] = v;
		v = a[i][1][0][1][0] + b[i][1][0][1][0]; b[i][1][0][1][0] = v;
		v = a[i][0][1][1][0] + b[i][0][1][1][0]; b[i][0][1][1][0] = v;
		v = a[i][1][1][1][0] + b[i][1][1][1][0]; b[i][1][1][1][0] = v;
		v = a[i][0][0][0][1] + b[i][0][0][0][1]; b[i][0][0][0][1] = v;
		v = a[i][1][0][0][1] + b[i][1][0][0][1]; b[i][1][0][0][1] = v;
		v = a[i][0][1][0][1] + b[i][0][1][0][1]; b[i][0][1][0][1] = v;
		v = a[i][1][1][0][1] + b[i][1][1][0][1]; b[i][1][1][0][1] = v;
		v = a[i][0][0][1][1] + b[i][0][0][1][1]; b[i][0][0][1][1] = v;
		v = a[i][1][0][1][1] + b[i][1][0][1][1]; b[i][1][0][1][1] = v;
		v = a[i][0][1][1][1] + b[i][0][1][1][1]; b[i][0][1][1][1] = v;
		v = a[i][1][1][1][1] + b[i][1][1][1][1]; b[i][1][1][1][1] = v;
	}
}

int get_line(char *buffer, size_t buflen, FILE *fp)
{
	char *end = buffer + buflen - 1; /* Allow space for null terminator */
	char *dst = buffer;
	int c;

	while ((c = getc(fp)) != EOF && c != '\n' && dst < end) *dst++ = c;
	*dst = '\0';

	return((c == EOF && dst == buffer) ? EOF : dst - buffer);
}

int put_line(char *buffer, size_t buflen, FILE *fp)
{
	char *end = buffer + buflen - 1; /* Allow space for null terminator */
	char *dst = buffer;
	int c;

	c = fprintf( fp, "%s\n", buffer );
		
	return(c);
}

