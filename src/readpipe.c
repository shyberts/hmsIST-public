#include "util.h"
#include "args.h"
#include "readpipe.h"

void     readreal( FILE* in_fp, float* stream_r,  int N )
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

void     readfile( FILE* in_fp, float* stream_r, float* stream_i,  int N )
{

        int     n;

	n = fread( stream_r, sizeof( float ), N, in_fp );
	if ( n != N ) fprintf( stderr, "input error!\n" );

	n = fread( stream_i, sizeof( float ), N, in_fp );
	if ( n != N ) fprintf( stderr, "input error!\n" );

}


void    readPipe( FILE *in_fp, void* data_in, param_t* Param, arg_t arg )
{
        int     x, y, z, t, u;

        int     *Count = NULL;
        Count = (int*) malloc( Param->ft_end * sizeof( int ) );

	static  float   *stream_r = NULL, *stream_i = NULL;

	if ( !stream_r ) stream_r = (float*) malloc( Param->X_final * sizeof(float) );
	if ( !stream_i ) stream_i = (float*) malloc( Param->X_final * sizeof(float) );

	switch ( arg.dim ) {
		case 1: {
			fftw_complex	*fftw_in = (fftw_complex*) data_in ;


			readfile( in_fp, stream_r, stream_i, Param->X_final );

			for ( x = 0 ; x < Param->X_final ; x++ ) {
				fftw_in[x][0] = stream_r[x];
				fftw_in[x][1] = stream_i[x];
			}

		} break;
		case 2: {
			fftw_quart	*fftw_2D_in = (fftw_quart*) data_in ;

			for ( y = 0 ; y < Param->Y_final ; y++ ) {

				fprintf( stderr, "Y: %d/%d\n", y, Param->Y_final );
				readfile( in_fp, stream_r, stream_i, Param->X_final );

				for ( x = 0 ; x < Param->X_final ; x++ ) {
					long	c = coord2( 0, 0, y, x, Param );
					fftw_2D_in[c][0][0] = stream_r[x];
					fftw_2D_in[c][0][1] = stream_i[x];
				}
	
				readfile( in_fp, stream_r, stream_i, Param->X_final );
	
				for ( x = 0 ; x < Param->X_final ; x++ ) {
					long	c = coord2( 0, 0, y, x, Param );
					fftw_2D_in[c][1][0] = stream_r[x];
					fftw_2D_in[c][1][1] = stream_i[x];
				}
	
			}
		} break;
		case 3: {
			fftw_oct	*fftw_3D_in = (fftw_oct*) data_in ;

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {

					readfile( in_fp, stream_r, stream_i, Param->X_final );

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][0][0][0] = stream_r[x];
						fftw_3D_in[c][0][0][1] = stream_i[x];
					}

					readfile( in_fp, stream_r, stream_i, Param->X_final );
	
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][0][1][0] = stream_r[x] ;
						fftw_3D_in[c][0][1][1] = stream_i[x];
					}

				}
				for ( y = 0 ; y < Param->Y_final ; y++ ) {

					readfile( in_fp, stream_r, stream_i, Param->X_final );

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][1][0][0] = stream_r[x];
						fftw_3D_in[c][1][0][1] = stream_i[x];
					}

					readfile( in_fp, stream_r, stream_i, Param->X_final );
	
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c = coord2( 0, z, y, x, Param );
						fftw_3D_in[c][1][1][0] = stream_r[x] ;
						fftw_3D_in[c][1][1][1] = stream_i[x];
					}

				}
			}
		} break;
		case 4: {
			fftw_hex	*fftw_4D_in = (fftw_hex*) data_in ;
			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {

						readfile( in_fp, stream_r, stream_i, Param->X_final );

						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][0][0][0] = stream_r[x];
							fftw_4D_in[c][0][0][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_final );
	
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][0][1][0] = stream_r[x] ;
							fftw_4D_in[c][0][0][1][1] = stream_i[x];
						}

					}
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
	
						readfile( in_fp, stream_r, stream_i, Param->X_final );

						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][1][0][0] = stream_r[x];
							fftw_4D_in[c][0][1][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_final );
		
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][0][1][1][0] = stream_r[x] ;
							fftw_4D_in[c][0][1][1][1] = stream_i[x];
						}

					}
				}
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {

						readfile( in_fp, stream_r, stream_i, Param->X_final );

						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][0][0][0] = stream_r[x];
							fftw_4D_in[c][1][0][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_final );
	
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][0][1][0] = stream_r[x] ;
							fftw_4D_in[c][1][0][1][1] = stream_i[x];
						}

					}
					for ( y = 0 ; y < Param->Y_final ; y++ ) {

						readfile( in_fp, stream_r, stream_i, Param->X_final );

						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][1][0][0] = stream_r[x];
							fftw_4D_in[c][1][1][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_final );
	
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							long	c =  coord2( t, z, y, x, Param );
							fftw_4D_in[c][1][1][1][0] = stream_r[x] ;
							fftw_4D_in[c][1][1][1][1] = stream_i[x];
						}

					}
				}
			}
		} break;
		case 5: {
			fftw_b32    *fftw_5D_in = (fftw_b32*) data_in;
if (arg.debug ) fprintf( stderr, "Enter readPipe 5D\n" );

	int c;
	static  float   *stream_r = NULL, *stream_i = NULL;

	if ( !stream_r ) stream_r = (float*) malloc( Param->X_final * sizeof(float) );
	if ( !stream_i ) stream_i = (float*) malloc( Param->X_final * sizeof(float) );

#define	READ_5D( A, B ) \
	readfile( in_fp, stream_r, stream_i, Param->X_final ); \
	for ( x = 0 ; x < Param->X_final; x++ ) { \
	long	c =  coord2_32( u, t, z, y, x, Param ); \
 \
		A = stream_r[x]; \
		B = stream_i[x]; \
	}


	fprintf(stderr, " Param->X_final : %d\n", Param->X_final);
        fprintf(stderr, " Param->Y_final : %d\n", Param->Y_final);
        fprintf(stderr, " Param->Z_final : %d\n", Param->Z_final);
        fprintf(stderr, " Param->T_final : %d\n", Param->T_final);
        fprintf(stderr, " Param->U_final : %d\n", Param->U_final);

fprintf( stderr, "fftw_5D_in %p\n", fftw_5D_in );

		for ( u = 0 ; u < Param->U_final ; u++ ) {
fprintf(stderr, "U %d/%d\n", u, Param->U_final );
			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
// fprintf(stderr, "Y %d/%d\n", y, Param->Y_final );
						READ_5D( fftw_5D_in[c][0][0][0][0][0], fftw_5D_in[c][0][0][0][0][1] ); 
						READ_5D( fftw_5D_in[c][0][0][0][1][0], fftw_5D_in[c][0][0][0][1][1] ); 
					}
#if (1)
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						READ_5D( fftw_5D_in[c][0][0][1][0][0], fftw_5D_in[c][0][0][1][0][1] ); 
						READ_5D( fftw_5D_in[c][0][0][1][1][0], fftw_5D_in[c][0][0][1][1][1] ); 
					}
				}
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						READ_5D( fftw_5D_in[c][0][1][0][0][0], fftw_5D_in[c][0][1][0][0][1] ); 
						READ_5D( fftw_5D_in[c][0][1][0][1][0], fftw_5D_in[c][0][1][0][1][1] ); 
					}
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						READ_5D( fftw_5D_in[c][0][1][1][0][0], fftw_5D_in[c][0][1][1][0][1] ); 
						READ_5D( fftw_5D_in[c][0][1][1][1][0], fftw_5D_in[c][0][1][1][1][1] ); 
					}
				}
			}
			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						READ_5D( fftw_5D_in[c][1][0][0][0][0], fftw_5D_in[c][1][0][0][0][1] ); 
						READ_5D( fftw_5D_in[c][1][0][0][1][0], fftw_5D_in[c][1][0][0][1][1] ); 
					}
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						READ_5D( fftw_5D_in[c][1][0][1][0][0], fftw_5D_in[c][1][0][1][0][1] ); 
						READ_5D( fftw_5D_in[c][1][0][1][1][0], fftw_5D_in[c][1][0][1][1][1] ); 
					}
				}
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						READ_5D( fftw_5D_in[c][1][1][0][0][0], fftw_5D_in[c][1][1][0][0][1] ); 
						READ_5D( fftw_5D_in[c][1][1][0][1][0], fftw_5D_in[c][1][1][0][1][1] ); 
					}
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						READ_5D( fftw_5D_in[c][1][1][1][0][0], fftw_5D_in[c][1][1][1][0][1] ); 

						READ_5D( fftw_5D_in[c][1][1][1][1][0], fftw_5D_in[c][1][1][1][1][1] ); 
					}
#endif
				}
			} }

		} break;
	}
fprintf( stderr, "readPipe exiting \n" );;

//	if ( Count ) free( Count );	Creates problems!  Better have the mem leak!
}
