#include "util.h"

#include "args.h"
#include "readpipe.h"
#include "read_directpipe.h"

void    readPipeDirect( FILE *in_fp, void* data_in, int *N_init, param_t* Param, arg_t arg, int coord_choice, sampling_t* Sampling )
{
        int     x, y, z, t;
	int	i, q, nr = 0;

        int     *Count = NULL;
        Count = (int*) malloc( Param->ft_end * sizeof( int ) );

	static  float   *stream_r = NULL, *stream_i = NULL;

if (arg.debug) fprintf( stderr, "Param->X_init : %d \n", Param->X_init );

	if ( !stream_r ) stream_r = (float*) malloc( Param->X_init * sizeof(float) );
	if ( !stream_i ) stream_i = (float*) malloc( Param->X_init * sizeof(float) );

	switch ( arg.dim ) {
		case 2: {
			fftw_quart	*fftw_2D_in = (fftw_quart*) data_in ;

			if ( Sampling ) {
				for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < Sampling->obtained.n ; q += Param->X_final ) {
					int	eq = Sampling->obtained.v[q];
					if ( arg.debug ) fprintf( stderr, "q: %d/%d eq = %d\n", q, *N_init+Sampling->reject.n, eq);
					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
						nr += 1;
					}
					else {

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_2D_in[c][0][0] = stream_r[x];
							fftw_2D_in[c][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_2D_in[c][1][0] = stream_r[x];
							fftw_2D_in[c][1][1] = stream_i[x];
						}
					}
				}
			}
			else {
				readPipe( in_fp, data_in, Param, arg );
			}
		} break;

		case 3: {
			fftw_oct	*fftw_3D_in = (fftw_oct*) data_in ;

			if ( Sampling ) {
				for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < Sampling->obtained.n ; q += Param->X_final ) {
					int	eq = Sampling->obtained.v[q];
					if ( arg.debug ) fprintf( stderr, "q: %d/%d eq = %d\n", q, *N_init+Sampling->reject.n, eq);
					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
						nr += 1;
					}
					else {
						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_3D_in[c][0][0][0] = stream_r[x];
							fftw_3D_in[c][0][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_3D_in[c][0][1][0] = stream_r[x];
							fftw_3D_in[c][0][1][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_3D_in[c][1][0][0] = stream_r[x];
							fftw_3D_in[c][1][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_3D_in[c][1][1][0] = stream_r[x];
							fftw_3D_in[c][1][1][1] = stream_i[x];
						}
					}
				}
			}
			else {
				readPipe( in_fp, data_in, Param, arg );
			}

		} break;
		case 4: {
			fftw_hex	*fftw_4D_in = (fftw_hex*) data_in ;

			if ( Sampling ) {
				for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < Sampling->obtained.n ; q += Param->X_init ) {
					int	eq = Sampling->obtained.v[q];
					if ( arg.debug ) fprintf( stderr, "q: %d/%d eq = %d\n", q, *N_init+Sampling->reject.n, eq);
					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
						nr += 1;
					}
					else {
						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][0][0][0][0] = stream_r[x];
							fftw_4D_in[c][0][0][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][0][0][1][0] = stream_r[x];
							fftw_4D_in[c][0][0][1][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][0][1][0][0] = stream_r[x];
							fftw_4D_in[c][0][1][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][0][1][1][0] = stream_r[x];
							fftw_4D_in[c][0][1][1][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][1][0][0][0] = stream_r[x];
							fftw_4D_in[c][1][0][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][1][0][1][0] = stream_r[x];
							fftw_4D_in[c][1][0][1][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][1][1][0][0] = stream_r[x];
							fftw_4D_in[c][1][1][0][1] = stream_i[x];
						}

						readfile( in_fp, stream_r, stream_i, Param->X_init );

						for ( x = 0 ; x < Param->X_init ; x++ ) {
							int	c = x + eq;
							fftw_4D_in[c][1][1][1][0] = stream_r[x];
							fftw_4D_in[c][1][1][1][1] = stream_i[x];
						}
					}
				}
			}
			else {
				readPipe( in_fp, data_in, Param, arg );
			}
		} break;
	}

//	if ( Count ) free( Count );	Creates problems!  Better have the mem leak!
}

