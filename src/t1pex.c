#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <values.h>
#include <fftw3/fftw3.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_multimin.h>

#include "args.h"
#include "args_t1pex.h"
#include "util.h"
#include "fdatap.h"
#include "readheader_pipe2pipe.h"
#include "readpipe.h"
#include "writepipe.h"
#include "fft_util.h"
#include "fft_full.h"

//gsl_multimin_fminimizer_type	*T = gsl_multimin_fminimizer_nmsimplex;

fftw_complex	*fftw_X_slice = NULL;
fftw_complex	*fftw_Y_slice = NULL;

fftw_complex	*fftw_1D_time, *fftw_1D_freq;
fftw_complex	*fftw_1D_input, *fftw_1D_tmp;

fftw_quart	*fftw_2D_time, *fftw_2D_freq;
fftw_quart	*fftw_2D_input, *fftw_2D_tmp;

param_t		*Param;
arg_t		arg;
int		N_final;
FILE		*in_fp;
FILE		*out_fp;
FILE		*out_1_fp, *out_2_fp, *out_3_fp, *out_4_fp;
float		fdata[512];


double	f_value( fftw_quart *data, param_t *p )
{
	int	x, y;
	long double	result = 0.0;

	for ( x = 0 ; x < p->X_final ; x++ ) {
		for ( y = 0 ; y < p->Y_final ; y++ ) {

			int	c = coord2( 0, 0, y, x, Param );

			double	a = sqrt( data[c][0][0]*data[c][0][0] +
					  data[c][0][1]*data[c][0][1] +
					  data[c][1][0]*data[c][1][0] +
					  data[c][1][1]*data[c][1][1] );

	//	 	if ( !a ) a = DBL_MIN;
			if ( x < 2 && y < 2 ) {
				fprintf( stderr, "%e,", a );
			}
			result += a;
		}
	}
	fprintf( stderr,"\n f = %f\n", (double)result );
	return( (double)result );
}

double	z_value( fftw_quart *data, param_t *p )
{
	int	x, y;
	long double	result = 0.0;

	fprintf( stderr,"entering z_value\n");

	for ( x = 0 ; x < p->X_final ; x++ ) { 

		fprintf( stderr,"x = %d  \n", x ) ;
		
		if (x > 390 && x < 410 ) for ( y = 0 ; y < p->Y_final ; y++ ) {

			fprintf( stderr,"y = %d \n", y) ;
			if ( y < 130 ) {
			int	c = coord2( 0, 0, y, x, Param );

			fprintf( stderr,"value: %f %f %f %f - \n", data[c][0][0], data[c][0][1],data[c][1][0],data[c][1][1]);

			data[c][0][0] = 0.0;
			data[c][0][1] = 0.0;
			data[c][1][0] = 0.0;
			data[c][1][1] = 0.0;

			fprintf( stderr,"zeroed  %d %d\n", x, y );
			}
		}
	}
	fprintf( stderr,"exiting z_value\n");

	return( (double)result );
}

double	write_spec(const gsl_vector *v, void *param )
{
	int	x, y;
	int	N_iter;

	double	r;
	double	ph1;

	static	int number =0;
	fftw_quart* input = (void*) param;

	for ( y = 0 ; y < Param->Y_final ; y++ ) {

		ph1 = gsl_vector_get(v, y) * M_PI / 360.0 ;

		fprintf( stderr, "%d, %f\n", y, ph1 );

//		for ( x = 0 ; x < Param->X_final ; x++ ) {
//			double	phase1  = x*ph1/(double)Param->X_final;
//			double	cos_ph1 = cos( phase1 );
//			double	sin_ph1 = sin( phase1 );

//			int	c = coord2( 0, 0, y, x, Param );

//			fftw_2D_time[c][0][0] =  cos_ph1*input[c][0][0] + sin_ph1*input[c][0][1];
//			fftw_2D_time[c][0][1] = -sin_ph1*input[c][0][0] + cos_ph1*input[c][0][1];

//			fftw_2D_time[c][1][0] =  cos_ph1*input[c][1][0] + sin_ph1*input[c][1][1];
//			fftw_2D_time[c][1][1] = -sin_ph1*input[c][1][0] + cos_ph1*input[c][1][1];

//		}

	}
						
	writePipe( out_fp, fftw_2D_time, Param, arg );
}


double	my_f (const gsl_vector *v, void *param )
{
	int	x, y;
	int	N_iter;

	double	r,q;
	double	ph1;
	char	filename[40];

	static	int number =0;
	fftw_quart* input = (void*) param;


	fprintf( stderr, "%d\n", number++ );

	for ( y = 0 ; y < Param->twoY_final ; y++ ) {

		ph1 = gsl_vector_get(v, y) * M_PI / 360.0 ;

		if ( ph1 != 0.0 ) fprintf( stderr, "%d, %f\n", y, ph1 );

		double	phase0  = y*ph1/(double)Param->twoY_final;
		double	cos_ph0 = cos( phase0 );
		double	sin_ph0 = sin( phase0 );

		if ( ph1 != 0.0 ) fprintf( stderr, "phase0 = %lf, cos_ph0 = %lf, sin_ph0 = %lf\n", phase0, cos_ph0, sin_ph0);

		for ( x = 0 ; x < Param->twoX_final ; x++ ) {
			double	phase1  = x*ph1/(double)Param->twoX_final;
			double	cos_ph1 = cos( phase1 );
			double	sin_ph1 = sin( phase1 );

			int	c = coord2( 0, 0, y, x, Param );


			fftw_2D_time[c][0][0] =  cos_ph0*fftw_2D_tmp[c][0][0] + sin_ph0*fftw_2D_tmp[c][1][0];
			fftw_2D_time[c][0][0] = -sin_ph0*fftw_2D_tmp[c][0][0] + cos_ph0*fftw_2D_tmp[c][1][0];

			fftw_2D_time[c][0][1] =  cos_ph0*fftw_2D_tmp[c][0][1] + sin_ph0*fftw_2D_tmp[c][1][1];
			fftw_2D_time[c][1][1] = -sin_ph0*fftw_2D_tmp[c][0][1] + cos_ph0*fftw_2D_tmp[c][1][1];


#if( 0 )			
			fftw_2D_time[c][0][0] =  cos_ph1*fftw_2D_tmp[c][0][0] + sin_ph1*fftw_2D_tmp[c][0][1];
			fftw_2D_time[c][0][1] = -sin_ph1*fftw_2D_tmp[c][0][0] + cos_ph1*fftw_2D_tmp[c][0][1];

			fftw_2D_time[c][1][0] =  cos_ph1*fftw_2D_tmp[c][1][0] + sin_ph1*fftw_2D_tmp[c][1][1];
			fftw_2D_time[c][1][1] = -sin_ph1*fftw_2D_tmp[c][1][0] + cos_ph1*fftw_2D_tmp[c][1][1];
#endif
		}

	}

	switch (arg.dim ) {
		case 1: {
				N_iter = Param->twoX_final;
				fprintf( stderr, "+\n");
				fftw_1D_input = ( fftw_complex* ) fftw_malloc ( N_iter * sizeof( fftw_complex) );
				fftw_1D_time = ( fftw_complex*) fftw_malloc ( N_iter * sizeof( fftw_complex ) );
				fftw_1D_freq = ( fftw_complex*) fftw_malloc ( N_iter * sizeof( fftw_complex ) );
					

				readPipe( in_fp, fftw_1D_input, Param, arg );
	 			fftw_1D( fftw_1D_input, fftw_1D_freq, +1, Param );
				return(0);
				break;
			}
		case 2: {
				fftw_2D( fftw_2D_time, fftw_2D_freq, +1, Param );

				N_iter = Param->twoY_final * Param->twoX_final;

				for( y = 0 ; y < Param->twoY_final ; y += 1 ) {
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_X_slice[x][0] = fftw_2D_freq[c][0][0];
						fftw_X_slice[x][1] = fftw_2D_freq[c][0][1];
					}
					f_cs50percent( fftw_X_slice, Param->twoX_final );
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][0] = fftw_X_slice[x][0];
						fftw_2D_freq[c][0][1] = fftw_X_slice[x][1];
					}
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_X_slice[x][0] = fftw_2D_freq[c][1][0];
						fftw_X_slice[x][1] = fftw_2D_freq[c][1][1];
					}
					f_cs50percent( fftw_X_slice, Param->twoX_final );
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][1][0] = fftw_X_slice[x][0];
						fftw_2D_freq[c][1][1] = fftw_X_slice[x][1];
					}
				}
				for( x = 0 ; x < Param->twoX_final ; x += 1 ) {
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][0];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][0];
					}
					f_cs50percent( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][0] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][0] = fftw_Y_slice[y][1];
					}
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][1];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][1];
					}
					f_cs50percent( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][1] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][1] = fftw_Y_slice[y][1];
					}
				}
				for( x = 0 ; x < Param->twoX_final ; x += 1 ) {
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][0];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][0];
					}
					f_invert( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][0] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][0] = fftw_Y_slice[y][1];
					}
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][1];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][1];
					}
					f_invert( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][1] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][1] = fftw_Y_slice[y][1];
					}
				}
						
		//		writePipe( out_fp, fftw_2D_freq, Param, arg );

				break;
			}

	}
			if ( number < 16 ) {

			sprintf( filename, "arg-%0d_1_out.ft2", number );
			if ( (out_1_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_1_out.ft2" );
				exit( 1 );
			}

			sprintf( filename, "arg-%0d_2_out.ft2", number );
			if ( (out_2_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_2_out.ft2" );
				exit( 1 );
			}

			sprintf( filename, "arg-%0d_3_out.ft2", number );
			if ( (out_3_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_3_out.ft2" );
				exit( 1 );
			}

			sprintf( filename, "arg-%0d_4_out.ft2", number );
			if ( (out_4_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_4_out.ft2" );
				exit( 1 );
			}

			write_pipe2pipe_2D_header( fdata, out_1_fp );
			write_pipe2pipe_2D_header( fdata, out_2_fp );
			write_pipe2pipe_2D_header( fdata, out_3_fp );
			write_pipe2pipe_2D_header( fdata, out_4_fp );

	writePipe( out_1_fp, fftw_2D_input, Param, arg );
	writePipe( out_2_fp, fftw_2D_time, Param, arg );
	writePipe( out_3_fp, fftw_2D_freq, Param, arg );
	writePipe( out_4_fp, fftw_2D_tmp, Param, arg );

			fclose(out_1_fp);
			fclose(out_2_fp);
			fclose(out_3_fp);
			fclose(out_4_fp);
			}


//	fftw_2D( fftw_2D_input, fftw_2D_freq, +1, Param );

	r = f_value( fftw_2D_freq, Param );

	return( r );

}

double	my_df (const gsl_vector *v, void *param )
{
	int	x, y;
	int	N_iter;

	double	r,q;
	double	ph1;

	static	int number =0;
	fftw_quart* input = (void*) param;

	fprintf( stderr, "%d\n", number++ );

	for ( y = 0 ; y < Param->Y_final ; y++ ) {


		ph1 = gsl_vector_get(v, y) * M_PI / 360.0 ;

	//	fprintf( stderr, "%d, %f\n", y, ph1 );

		for ( x = 0 ; x < Param->X_final ; x++ ) {
			double	phase1  = x*ph1/(double)Param->X_final;
			double	Dcos_ph1 = sin( phase1 ) * x / (double)Param->X_final;
			double	Dsin_ph1 = -cos( phase1 ) * x / (double)Param->X_final;

			int	c = coord2( 0, 0, y, x, Param );

			fftw_2D_time[c][0][0] =  Dcos_ph1*input[c][0][0] + Dsin_ph1*input[c][0][1];
			fftw_2D_time[c][0][1] = -Dsin_ph1*input[c][0][0] + Dcos_ph1*input[c][0][1];

			fftw_2D_time[c][1][0] =  Dcos_ph1*input[c][1][0] + Dsin_ph1*input[c][1][1];
			fftw_2D_time[c][1][1] = -Dsin_ph1*input[c][1][0] + Dcos_ph1*input[c][1][1];

		}

	}

	switch (arg.dim ) {
		case 1: {
				N_iter = Param->twoX_final;
				fprintf( stderr, "+\n");
				fftw_1D_input = ( fftw_complex* ) fftw_malloc ( N_iter * sizeof( fftw_complex) );
				fftw_1D_time = ( fftw_complex*) fftw_malloc ( N_iter * sizeof( fftw_complex ) );
				fftw_1D_freq = ( fftw_complex*) fftw_malloc ( N_iter * sizeof( fftw_complex ) );
					

				readPipe( in_fp, fftw_1D_input, Param, arg );
	 			fftw_1D( fftw_1D_input, fftw_1D_freq, +1, Param );
				writePipe( out_fp, fftw_1D_freq, Param, arg );
				return(0);
				break;
			}
		case 2: {
				fftw_2D( fftw_2D_time, fftw_2D_freq, +1, Param );

				N_iter = Param->twoY_final * Param->twoX_final;

				for( y = 0 ; y < Param->twoY_final ; y += 1 ) {
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_X_slice[x][0] = fftw_2D_freq[c][0][0];
						fftw_X_slice[x][1] = fftw_2D_freq[c][0][1];
					}
					f_cs50percent( fftw_X_slice, Param->twoX_final );
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][0] = fftw_X_slice[x][0];
						fftw_2D_freq[c][0][1] = fftw_X_slice[x][1];
					}
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_X_slice[x][0] = fftw_2D_freq[c][1][0];
						fftw_X_slice[x][1] = fftw_2D_freq[c][1][1];
					}
					f_cs50percent( fftw_X_slice, Param->twoX_final );
					for( x = 0 ; x < Param->twoX_final ; x += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][1][0] = fftw_X_slice[x][0];
						fftw_2D_freq[c][1][1] = fftw_X_slice[x][1];
					}
				}
				for( x = 0 ; x < Param->twoX_final ; x += 1 ) {
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][0];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][0];
					}
					f_cs50percent( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][0] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][0] = fftw_Y_slice[y][1];
					}
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][1];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][1];
					}
					f_cs50percent( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][1] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][1] = fftw_Y_slice[y][1];
					}
				}
				for( x = 0 ; x < Param->twoX_final ; x += 1 ) {
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][0];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][0];
					}
					f_invert( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][0] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][0] = fftw_Y_slice[y][1];
					}
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_Y_slice[y][0] = fftw_2D_freq[c][0][1];
						fftw_Y_slice[y][1] = fftw_2D_freq[c][1][1];
					}
					f_invert( fftw_Y_slice, Param->twoY_final );
					for( y = 0 ; y < Param->twoY_final ; y += 1) {
						int c = coord2( 0, 0, y, x, Param );
						fftw_2D_freq[c][0][1] = fftw_Y_slice[y][0];
						fftw_2D_freq[c][1][1] = fftw_Y_slice[y][1];
					}
				}
						
		//		writePipe( out_fp, fftw_2D_freq, Param, arg );

				break;
			}
	}

//	fftw_2D( fftw_2D_input, fftw_2D_freq, +1, Param );

//	r = f_value( fftw_2D_freq, Param );

//	return( r );

}

/* The gradient of f, df = (df/dx, df/dy). */

void	info( void )
{
	exit( 0 );
}

int	main( int argc, char* *argv)
{
	
	int		N, N_iter = 0;
	int		N_init = 0;

	int		verb = 1;
	int		*d;
	int		k;
	int		x, y;
	float		*stream_r, *stream_i;
	char		file_name[10240];


	in_fp = stdin;
	out_fp = stdout;

	fprintf( stderr, "enter\n");

	/* aqcire_args( &N_final, file_name, &verb, argc, argv ); */

	fprintf( stderr, "*\n");
	Param = (param_t*) malloc( sizeof( param_t ) );

	/* configure arg and Param */ 

	arg_init( &arg );

	arg_scan( &arg, argc, argv );

	fprintf( stderr, "*\n");

	{
		Param->X_init = 0;
		Param->Y_init = 0;
		Param->Z_init = 0;
		Param->T_init = 0;

		Param->X_final = arg.X_final;
		Param->Y_final = arg.Y_final;
		Param->Z_final = arg.Z_final;
		Param->T_final = arg.T_final;
		Param->twoX_final = arg.X_final;
		Param->twoY_final = arg.Y_final;
		Param->twoZ_final = arg.Z_final;
		Param->twoT_final = arg.T_final;
		for ( k = 1 ; k <= arg.intZF ; k++ ) {
			Param->twoX_final *= 2;
			Param->twoY_final *= 2;
			Param->twoZ_final *= 2;
			Param->twoT_final *= 2;
		}
	}
	if ( strcmp( arg.in_name, "" ) ) {
		if ( (in_fp = fopen( arg.in_name, "r")) == NULL ) {
			fprintf( stderr, "Cannot find file %s!\n", arg.in_name );
			exit( 1 );
		}
	}

	if ( strcmp( arg.out_name, "" ) ) {
		if ( (out_fp = fopen( arg.out_name, "w")) == NULL ) {
			fprintf( stderr, "Cannot write file %s!\n", arg.out_name );
			exit( 1 );
		}
	}



	fprintf( stderr, "*\n");
	fread( fdata, sizeof( float ), 512, in_fp );
	fprintf( stderr, "*\n");
	/* aqcire_args( &N_final, file_name, &verb, argc, argv ); */

	fprintf( stderr, "*\n");
	switch (arg.dim ) {
		case 1: {
			read_pipe2pipe_1D_header( fdata, &N_init, &N_iter, out_fp, NULL, Param, &arg, NULL ); 
			fprintf( stderr, "Param->X_final: %d\n", Param->X_final );
			break;
			}
		case 2: {
			read_pipe2pipe_2D_header( fdata, &N_init, &N_iter, out_fp, NULL, Param, &arg, NULL ); 
			fprintf( stderr, "Param->Y_final: %d, Param->X_final: %d\n", Param->Y_final, Param->X_final); 
			fprintf( stderr, "Param->Y_init: %d, Param->X_init: %d\n", Param->Y_init, Param->X_init); 
			fprintf( stderr, "arg->Y_final: %d, arg->X_final: %d\n", arg.Y_final, arg.X_final); 
			break;
			}
	}

	{
		Param->X_final = Param->X_init;
		Param->Y_final = Param->Y_init;
		Param->Z_final = Param->Z_init;
		Param->T_final = Param->T_init;

		Param->twoX_final = Param->X_final;
		Param->twoY_final = Param->Y_final;
		Param->twoZ_final = Param->Z_final;
		Param->twoT_final = Param->T_final;
		for ( k = 1 ; k <= arg.intZF ; k++ ) {

			Param->twoX_final *= 2;
			Param->twoY_final *= 2;
			Param->twoZ_final *= 2;
			Param->twoT_final *= 2;
		}
	}

	switch (arg.dim ) {
		case 2: {
			fprintf( stderr, "+\n");
			N_iter = Param->twoX_final * Param->twoY_final;
			fprintf( stderr, "%d, %d, %d\n", N_iter, Param->twoX_final, Param->twoY_final );
			fftw_2D_input = ( fftw_quart* ) fftw_malloc ( N_iter * sizeof( fftw_quart) );
			fftw_2D_time = ( fftw_quart*) fftw_malloc ( N_iter * sizeof( fftw_quart ) );
			fftw_2D_freq = ( fftw_quart*) fftw_malloc ( N_iter * sizeof( fftw_quart ) );
			fftw_2D_tmp = ( fftw_quart*) fftw_malloc ( N_iter * sizeof( fftw_quart ) );
	fprintf( stderr, "fftw_2D_tmp %p\n",  fftw_2D_tmp );

			fftw_X_slice = ( fftw_complex*) fftw_malloc ( Param->twoX_final * sizeof( fftw_complex ) );
			fftw_Y_slice = ( fftw_complex*) fftw_malloc ( Param->twoY_final * sizeof( fftw_complex ) );

			readPipe( in_fp, fftw_2D_input, Param, arg );
			fftw_2D( fftw_2D_input,  fftw_2D_tmp, -1, Param );

			break;
			}
	} 

        size_t np = Param->twoY_final;
       	double *par;
fprintf( stderr, "np = %ld\n", np );
	par = (double*) malloc ( np * sizeof( double ) );
	fprintf( stderr, "+\n");

	fprintf( stderr, "f-start: %lf\n", f_value( fftw_2D_input, Param ));

       const gsl_multimin_fminimizer_type	*T = gsl_multimin_fminimizer_nmsimplex;
        gsl_multimin_fminimizer			*s = NULL;
        gsl_vector				*ss, *X;
        gsl_multimin_function			minex_func;
	fprintf( stderr, "+\n");

	size_t iter = 0, i;
	int status;
	double size; 

	fprintf( stderr, "+\n");
       /* Initial vertex size vector */
       ss = gsl_vector_alloc (np);

	fprintf( stderr, "+\n");
       /* Set all step sizes to 0 */
       gsl_vector_set_all (ss, 0.0);

	fprintf( stderr, "+\n");
       /* Starting point */
       X = gsl_vector_alloc (np);

	fprintf( stderr, "+\n");
//       for (y = 0 ; y < Param->Y_final ; y++ ) {
       for (y = 0 ; y < np ; y++ ) {
       		gsl_vector_set (X, y, -200.0);
//       		gsl_vector_set (X, y, 0.0);
       }
	fprintf( stderr, "O\n");


       minex_func.f = &my_f;
       minex_func.n = np;
       minex_func.params = fftw_2D_input;

	fprintf( stderr, "O\n");
       s = gsl_multimin_fminimizer_alloc (T, np);
	fprintf( stderr, "00\n");
       gsl_multimin_fminimizer_set (s, &minex_func, ss, X );

	fprintf( stderr, "O\n");
	d = malloc( Param->twoY_final * sizeof( int ) );

	if (verb) fprintf( stderr, "N_iter = %d, N_final = %d\n", N_iter, N_final );
	fprintf( stderr, "O\n");

	{

		int	iteration = 0;
		int	n;
		double	r;

		// write_spec( X, fftw_2D_input );

		if (verb) fprintf( stderr, "start iterate\n" );


       		do {
			int status;
			double size;
			char filename[40];

           		iteration++;
			fprintf( stderr, ">%d<\n", iteration );

//			for ( y = 0 ; y < Param->Y_final ; y++ ) {
//				fprintf( stderr, "     %d : %f\n", y, gsl_vector_get( s->x, y ) ); 
//			}


           		status = gsl_multimin_fminimizer_iterate (s);

         		if (status) break;

			size = gsl_multimin_fminimizer_size (s);
			fprintf( stderr, ">size %f<\n", size );

      			status = gsl_multimin_test_size (size, 1e-6);

			if (status == GSL_SUCCESS) {
          			printf ("converged to minimum at\n");

			fprintf( stderr, "get X\n" );

			 for ( y = 0 ; y < Param->Y_final ; y++ ) {
				fprintf( stderr, "     %d : %f\n", y, gsl_vector_get( s->x , y ) ); 
			}
			 fprintf( stderr, "get ss\n" );
			 for ( y = 0 ; y < Param->Y_final ; y++ ) {
				fprintf( stderr, "     %d : %f\n", y, gsl_vector_get( ss , y ) ); 
			}
        		}


		} while (iteration < arg.itr );

		fprintf( stderr, "forward fft\n" );
		fftw_2D( fftw_2D_time, fftw_2D_freq, +1, Param );
		fprintf( stderr, "z-value fft\n" );
		z_value( fftw_2D_freq, Param );
		fprintf( stderr, "backward fft\n" );
		fftw_2D( fftw_2D_freq, fftw_2D_time, -1, Param );
		write_spec( X, fftw_2D_tmp );

		fprintf( stderr, "f-end : %lf \n", f_value( fftw_2D_input, Param ) ); 

		 fprintf( stderr, "get X\n" );

		for ( y = 0 ; y < Param->Y_final ; y++ ) {
			fprintf( stderr, "     %d : %f\n", y, gsl_vector_get( s->x , y ) ); 
		}
		 fprintf( stderr, "get ss\n" );
		for ( y = 0 ; y < Param->Y_final ; y++ ) {
			fprintf( stderr, "     %d : %f\n", y, gsl_vector_get( ss , y ) ); 
		}

		gsl_multimin_fminimizer_free (s);
		gsl_vector_free (X);


		fflush( NULL );
	fprintf( stderr, "Q\n");
	
	}
	fprintf( stderr, "fftw_2D #4\n");
	{
		char	filename[40];

			sprintf( filename, "arg_1_out.ft2" );
			if ( (out_1_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_1_out.ft2" );
				exit( 1 );
			}

			sprintf( filename, "arg_2_out.ft2" );
			if ( (out_2_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_2_out.ft2" );
				exit( 1 );
			}

			sprintf( filename, "arg_3_out.ft2" );
			if ( (out_3_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_3_out.ft2" );
				exit( 1 );
			}

			sprintf( filename, "arg_4_out.ft2" );
			if ( (out_4_fp = fopen( filename, "w")) == NULL ) {
				fprintf( stderr, "Cannot write file %s!\n", "arg_4_out.ft2" );
				exit( 1 );
			}

			write_pipe2pipe_2D_header( fdata, out_1_fp );
			write_pipe2pipe_2D_header( fdata, out_2_fp );
			write_pipe2pipe_2D_header( fdata, out_3_fp );
			write_pipe2pipe_2D_header( fdata, out_4_fp );

	writePipe( out_1_fp, fftw_2D_input, Param, arg );
	writePipe( out_2_fp, fftw_2D_time, Param, arg );
	writePipe( out_3_fp, fftw_2D_freq, Param, arg );
	writePipe( out_4_fp, fftw_2D_tmp, Param, arg );

			fclose(out_1_fp);
			fclose(out_2_fp);
			fclose(out_3_fp);
			fclose(out_4_fp);
//	writePipe( out_fp, fftw_time, Param, arg );
//	writePipe( out_fp, fftw_2D_freq, Param, arg );
//
	}

	fprintf( stderr, "done!\n" ); fflush( NULL );
	
	fprintf( stderr, "free in, out!\n" ); fflush( NULL );

	fftw_free( fftw_2D_input );
	fftw_free( fftw_2D_time ); fftw_free( fftw_2D_freq );

}

