#include "util.h"

#include "args.h"
#include "readpipe.h"

void     readreal( FILE* in_fp, float* stream_r, int N )
{

        int     n;
	float	max = -1000, min = 1000;

	n = fread( stream_r, sizeof( float ), N, in_fp );
	if ( n != N ) fprintf( stderr, "input error!\n" );

	for ( n = 0 ; n < N ; n += 1 ) {
		if ( stream_r[n] < min ) min = stream_r[n];
		if ( stream_r[n] > max ) max = stream_r[n];
		fprintf( stderr, "n = %d, N = %d, stream_r[n] = %f, min = %f, max = %f\n", n, N, stream_r[n], min, max );
	}
	if ( -min > max ) max = -min;

	for ( n = 0 ; n < N ; n += 1 ) {
		stream_r[n] /= max;
		fprintf( stderr, "n = %d, N = %d, stream_r[n] = %f, min = %f, max = %f\n", n, N, stream_r[n], min, max );
	}
}

void     readfile( FILE* in_fp, float* stream_r, float* stream_i, int N )
{

        int     n;

	n = fread( stream_r, sizeof( float ), N, in_fp );
	if ( n != N ) fprintf( stderr, "input error!\n" );

	n = fread( stream_i, sizeof( float ), N, in_fp );
	if ( n != N ) fprintf( stderr, "input error!\n" );

}


void    readPipe( FILE *in_fp, void* data_in, param_t* Param, arg_t arg )
{
        int     x, y, z, t;

        int     *Count = NULL;
        Count = (int*) malloc( Param->ft_end * sizeof( int ) );

	static  float   *stream_r = NULL, *stream_i = NULL;

	if ( !stream_r ) stream_r = (float*) malloc( Param->X_init * sizeof(float) );
	if ( !stream_i ) stream_i = (float*) malloc( Param->X_init * sizeof(float) );

	switch ( arg.dim ) {
		case 1: {
			fftw_complex	*fftw_in = (fftw_complex*) data_in ;

if (arg.debug) fprintf( stderr, "readPipe, Param->X_init = %d\n", Param->X_init );

			readfile( in_fp, stream_r, stream_i, Param->X_init );

			for ( x = 0 ; x < Param->X_init ; x++ ) {
				int	c = coord2( 0, 0, 0, x, Param );
				fftw_in[c][0] = stream_r[x];
				fftw_in[c][1] = stream_i[x];
if (arg.debug) fprintf(stderr, "readPipe %d %f %f\n", x, stream_r[x], stream_i[x] );
			}

		} break;
		case 2: {
			fftw_quart	*fftw_2D_in = (fftw_quart*) data_in ;

			for ( y = 0 ; y < Param->Y_init ; y++ ) {

				fprintf( stderr, "Y: %d/%d\n", y, Param->Y_init );
				readfile( in_fp, stream_r, stream_i, Param->X_init );

				for ( x = 0 ; x < Param->X_init ; x++ ) {
					int	c = coord2( 0, 0, y, x, Param );
					fftw_2D_in[c][0][0] = stream_r[x];
					fftw_2D_in[c][0][1] = stream_i[x];
				}
	
				readfile( in_fp, stream_r, stream_i, Param->X_init );
	
				for ( x = 0 ; x < Param->X_init ; x++ ) {
					int	c = coord2( 0, 0, y, x, Param );
					fftw_2D_in[c][1][0] = stream_r[x];
					fftw_2D_in[c][1][1] = stream_i[x];
				}
	
			}
		} break;
		case 3: {
			fftw_oct	*fftw_3D_in = (fftw_oct*) data_in ;

			for ( z = 0 ; z < Param->Z_init ; z++ ) {
				for ( y = 0 ; y < Param->Y_init ; y++ ) {

					readfile( in_fp, stream_r, stream_i, Param->X_init );

					for ( x = 0 ; x < Param->X_init ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][0][0][0] = stream_r[x];
						fftw_3D_in[c][0][0][1] = stream_i[x];
					}

					readfile( in_fp, stream_r, stream_i, Param->X_init );
	
					for ( x = 0 ; x < Param->X_init ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][0][1][0] = stream_r[x] ;
						fftw_3D_in[c][0][1][1] = stream_i[x];
					}

				}
				for ( y = 0 ; y < Param->Y_init ; y++ ) {

					readfile( in_fp, stream_r, stream_i, Param->X_init );

					for ( x = 0 ; x < Param->X_init ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][1][0][0] = stream_r[x];
						fftw_3D_in[c][1][0][1] = stream_i[x];
					}

					readfile( in_fp, stream_r, stream_i, Param->X_init );
	
					for ( x = 0 ; x < Param->X_init ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][1][1][0] = stream_r[x] ;
						fftw_3D_in[c][1][1][1] = stream_i[x];
					}

				}
			}
		} break;
		case 4: {
			fftw_hex	*fftw_4D_in = (fftw_hex*) data_in ;
if ( arg.debug ) fprintf ( stderr, "T_init = %d, Z_init = %d, Y_init = %d, X_init = %d\n", Param->T_init, Param->Z_init, Param->Y_init, Param->X_init );
			for ( t = 0 ; t < Param->T_init ; t++ ) {
				for ( z = 0 ; z < Param->Z_init ; z++ ) {
					for ( y = 0 ; y < Param->Y_init ; y++ ) {

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][0][0][0] = stream_r[x];
							fftw_4D_in[c][0][0][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );
	
						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][0][1][0] = stream_r[x] ;
							fftw_4D_in[c][0][0][1][1] = stream_i[x];
						}

					}
					for ( y = 0 ; y < Param->Y_init ; y++ ) {
	
						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][1][0][0] = stream_r[x];
							fftw_4D_in[c][0][1][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );
		
						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][1][1][0] = stream_r[x] ;
							fftw_4D_in[c][0][1][1][1] = stream_i[x];
						}

					}
				}
				for ( z = 0 ; z < Param->Z_init ; z++ ) {
					for ( y = 0 ; y < Param->Y_init ; y++ ) {

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][0][0][0] = stream_r[x];
							fftw_4D_in[c][1][0][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );
	
						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][0][1][0] = stream_r[x] ;
							fftw_4D_in[c][1][0][1][1] = stream_i[x];
						}

					}
					for ( y = 0 ; y < Param->Y_init ; y++ ) {

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][1][0][0] = stream_r[x];
							fftw_4D_in[c][1][1][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );
	
						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][1][1][0] = stream_r[x] ;
							fftw_4D_in[c][1][1][1][1] = stream_i[x];
						}

					}
				}
			}
		} break;
	}
fprintf( stderr, "readPipe exiting \n" );;

//	if ( Count ) free( Count );	Creates problems!  Better have the mem leak!
}
