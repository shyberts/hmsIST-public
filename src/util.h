#ifndef	 _util_H
#define	 _util_H	1
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <fftw3.h>
#include "args.h"

#include "fdatap.h"

// #define	PI	3.1415926535
typedef	char		string[32];

typedef	fftw_complex	fftw_quart[2];
typedef	fftw_quart	fftw_oct[2];
typedef	fftw_oct	fftw_hex[2];
typedef	fftw_hex	fftw_b32[2];

typedef	struct	header_s {
	char		label[12];
	float		apod;
	float		sw;
	float		obs;
	float		orig;
	float		units;
	float		quadflag;
	float		ftflag;
	float		aqsign;
	float		lb;
	float		car;
	float		center;
	float		offppm;
	float		p0;
	float		p1;
	float		apodcode;
	float		apodq1;
	float		apodq2;
	float		apodq3;
	float		c1;
	float		zf;
	float		x1;
	float		xn;
	float		ftsize;
	float		tdsize;
}	header_t;

typedef	struct	deconv_s {
	double		lvl;
	double		dw;
	double		J;
}	deconv_t;

typedef	struct	param_s {
	int*	d;
	int	fn_end; /*N_pad*/
	long	ft_end;
	int	X_init;
	int	Y_init;
	int	Z_init;
	int	T_init;
	int	U_init;
	int	X_final;
	int	Y_final;
	int	Z_final;
	int	T_final;
	int	U_final;
	int	N_final;
	long	twoX_final;
	long	twoY_final;
	long	twoZ_final;
	long	twoT_final;
	long	twoU_final;
	int	xExt;
	int	yExt;
	int	zExt;
	int	tExt;
	int	uExt;
	int	method;
	int	ve;
	double	l2_of_residual_past;
	double	l2_of_residual_now;
	int	fft_partial;
	double	fixX;
	double	fixY;
	double	fixZ;
	double	fixT;
	double	fixU;
	int	fix_width;

	int	order;

	deconv_t*	deconv;
	header_t*	Xheader;

	long	no_of_zero;
	int	coord_choice;

}	param_t;

typedef	struct	ivect_s {
	int	*v;
	int	n;
}	ivect_t;

typedef struct	sampling_s {
	ivect_t obtained;
	ivect_t missing;
	ivect_t reject;
	ivect_t odd_even;
}	sampling_t;

typedef struct	super_s {
	sampling_t	Sampling;
        ivect_t	 *All;

        FILE	*l2r_fp;
        int	N;
        int	N_iter;
        int	N_init;
        arg_t	arg;
        param_t	*p;
}	super_t;

int     CmpInt( const void *a, const void *b );

int     CmpDouble( const void *a, const void *b );

long	double	median( int n, double* v );

long	coord1_32( int u, int t, int z, int y, int x, param_t *p );

int	coord1( int t, int z, int y, int x, param_t *p );

int	xloc1( int d, param_t *p );

int	yloc1( int d, param_t *p );

int	zloc1( int d, param_t *p );

int	tloc1( int d, param_t *p );

int	uloc1( int d, param_t *p );

long	coord2_32( int u, int t, int z, int y, int x, param_t *p );

int	coord2( int t, int z, int y, int x, param_t *p );

int	xloc2( int d, param_t *p );

int	yloc2( int d, param_t *p );

int	zloc2( int d, param_t *p );

int	tloc2( int d, param_t *p );

void	set_1D( fftw_complex a, fftw_complex b );
void	setcnj_1D( fftw_complex a, fftw_complex b );
void	set_2D( fftw_quart a, fftw_quart b );
void	set_3D( fftw_oct a, fftw_oct b );
void	set_4D( fftw_hex a, fftw_hex b );
void	set_5D( fftw_b32 a, fftw_b32 b );

void	setS_1D( fftw_complex b, double v );
void	setS_2D( fftw_quart b, double v );
void	setS_3D( fftw_oct b, double v );
void	setS_4D( fftw_hex b, double v );
void	setS_5D( fftw_b32 b, double v );

void	multS_1D( fftw_complex b, double v );
void	multS_2D( fftw_quart b, double v );
void	multS_3D( fftw_oct b, double v );
void	multS_4D( fftw_hex b, double v );
void	multS_5D( fftw_b32 b, double v );

void	divS_1D( fftw_complex b, double v );
void	divS_2D( fftw_quart b, double v );
void	divS_3D( fftw_oct b, double v );
void	divS_4D( fftw_hex b, double v );
void	divS_5D( fftw_b32 b, double v );

void	multVS_1D( fftw_complex* a, double v, param_t *p );

void	subV_1D( fftw_complex* a, fftw_complex* b, param_t *p );

void	subV_2D( fftw_quart* a, fftw_quart* b, param_t *p );

void	subV_3D( fftw_oct* a, fftw_oct* b, param_t *p );

void	subV_4D( fftw_hex* a, fftw_hex* b, param_t *p );

void	subV_5D( fftw_b32* a, fftw_b32* b, param_t *p );

void	addV_1D( fftw_complex* a, fftw_complex* b, param_t *p );

void	addV_2D( fftw_quart* a, fftw_quart* b, param_t *p );

void	addV_3D( fftw_oct* a, fftw_oct* b, param_t *p );

void	addV_4D( fftw_hex* a, fftw_hex* b, param_t *p );

void	addV_5D( fftw_b32* a, fftw_b32* b, param_t *p );

int	get_line(char *buffer, size_t buflen, FILE *fp);

int	put_line(char *buffer, size_t buflen, FILE *fp);

#endif	 /* _util_H */
