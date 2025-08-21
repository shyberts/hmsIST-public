#include "util.h"

#include "args.h"

void     readfile( FILE* in_fp, float* stream_r, int N )
{

        int     n;
//fprintf( stderr, "readfile stream_r = 0x%p, N = %d, in_fp = 0x%p\n", stream_r, N, in_fp );

	n = fread( stream_r, sizeof( float ), N, in_fp );
	if ( n != N ) fprintf( stderr, "input error!\n" );
//fprintf( stderr, "readfile exit\n" );
}


void    readShape( FILE *in_fp, void* data_in, param_t* Param, arg_t arg )
{
        int     x, y, z, t;

	static  float   *stream_r = NULL;

	if ( !stream_r ) stream_r = (float*) malloc( Param->X_init * sizeof(float) );
//fprintf( stderr,"readShape stream_r = 0x%p, Param->X_init = %d \n", stream_r, Param->X_init );

	switch ( arg.dim ) {
		case 1: {
//fprintf( stderr,"readShape case 1\n");
			double	*shape = (double*) data_in ;

			readfile( in_fp, stream_r, Param->X_init );

			for ( x = 0 ; x < Param->X_init ; x++ ) {
				int	c = coord1( 0, 0, 0, x, Param );
				shape[c] = stream_r[x];
			}

		} break;
		case 2: {
//fprintf( stderr,"readShape case 2\n");
			double	*shape = (double*) data_in ;
			int	X_end = Param->X_init;

			for ( y = 0 ; y < Param->Y_init ; y++ ) {

//fprintf( stderr,"readShape y = %d\n", y );
				readfile( in_fp, stream_r, Param->X_init );

				for ( x = 0 ; x < X_end ; x++ ) {
					int	c = coord1( 0, 0, y, x, Param );
//fprintf( stderr,"readShape Param->Y_init = %d, Param->Y_final = %d, Param->X_init = %d, Param->X_final = %d \n",Param->Y_init, Param->Y_final, Param->X_init, Param->X_final );

//fprintf( stderr,"readShape  X_end = %d, x = %d, y = %d, c = %d\n", X_end, x, y, c );
					shape[c] = stream_r[x];
				}
			}
		} break;
		case 3: {
//fprintf( stderr,"readShape case 3\n");
			double	*shape = (double*) data_in ;

			for ( z = 0 ; z < Param->Z_init ; z++ ) {
				for ( y = 0 ; y < Param->Y_init ; y++ ) {

					readfile( in_fp, stream_r, Param->X_init );

					for ( x = 0 ; x < Param->X_init ; x++ ) {
						int	c = coord1( 0, z, y, x, Param );
						shape[c] = stream_r[x];
					}
				}
			}
		} break;
		case 4: {
//fprintf( stderr,"readShape case 4\n");
			double	*shape = (double*) data_in ;
			for ( t = 0 ; t < Param->T_init ; t++ ) {
				for ( z = 0 ; z < Param->Z_init ; z++ ) {
					for ( y = 0 ; y < Param->Y_init ; y++ ) {

						readfile( in_fp, stream_r, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = coord1( t, z, y, x, Param );
							shape[c] = stream_r[x];
						}

					}
				}
			}
		} break;
	}
}

