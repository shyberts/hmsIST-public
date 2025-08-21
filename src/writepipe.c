#include "util.h"

#include "args.h"

void	write2file( FILE* out_fp, float* stream_r, float* stream_i, int N )
{

	int	n;

	n = fwrite( stream_r, sizeof( float ), N, out_fp );
	if ( n != N ) fprintf( stderr, "output error!\n" );

	n = fwrite( stream_i, sizeof( float ), N, out_fp );
	if ( n != N ) fprintf( stderr, "output error!\n" );
}


void     writePipe( FILE *out_fp, void* data_out, param_t* Param, arg_t arg )
{

	int	x, y, z, t;

	static	float	*stream_xr = NULL, *stream_xi = NULL;

	if ( !stream_xr ) stream_xr = (float*) malloc( Param->X_final * sizeof(float) );
	if ( !stream_xi ) stream_xi = (float*) malloc( Param->X_final * sizeof(float) );

	switch ( arg.dim ) {
		case 1: {
			fftw_complex   *fftw_out = ( fftw_complex*) data_out;
			for ( x = 0 ; x < Param->X_final ; x++ ) {
				int	c = coord2( 0, 0, 0, x, Param );

				stream_xr[x] = fftw_out[c][0];
				stream_xi[x] = fftw_out[c][1];
			}

			write2file( out_fp, stream_xr, stream_xi, Param->X_final );

		} break;
		case 2: {
			fftw_quart    *fftw_2D_out = (fftw_quart*) data_out;

			for ( y = 0 ; y < Param->Y_final ; y++ ) {
				for ( x = 0 ; x < Param->X_final ; x++ ) {
					int	c = coord2( 0, 0, y, x, Param );

					switch ( arg.swap_phases ) {
					case 0 :
						stream_xr[x] = fftw_2D_out[c][0][0];
						stream_xi[x] = fftw_2D_out[c][0][1];
						break;
					case 1 :
						stream_xr[x] = fftw_2D_out[c][0][0];
						stream_xi[x] = fftw_2D_out[c][1][0];
						break;
					}
				}

				write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				for ( x = 0 ; x < Param->X_final ; x++ ) {
					int	c = coord2( 0, 0, y, x, Param );

					switch ( arg.swap_phases ) {
					case 0 :
						stream_xr[x] = fftw_2D_out[c][1][0];
						stream_xi[x] = fftw_2D_out[c][1][1];
						break;
					case 1 :
						stream_xr[x] = fftw_2D_out[c][0][1];
						stream_xi[x] = fftw_2D_out[c][1][1];
						break;
					}
				}

				write2file( out_fp, stream_xr, stream_xi, Param->X_final );
			}
		} break;

		case 3: {
			fftw_oct    *fftw_3D_out = (fftw_oct*) data_out;

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );

						switch ( arg.swap_phases ) {
						case 0 :
							stream_xr[x] = fftw_3D_out[c][0][0][0];
							stream_xi[x] = fftw_3D_out[c][0][0][1];
							break;
						case 1 :
							stream_xr[x] = fftw_3D_out[c][0][0][0];
							stream_xi[x] = fftw_3D_out[c][1][0][0];
							break;
						}
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );

						switch ( arg.swap_phases ) {
						case 0 :
							stream_xr[x] = fftw_3D_out[c][0][1][0];
							stream_xi[x] = fftw_3D_out[c][0][1][1];
							break;
						case 1 :
							stream_xr[x] = fftw_3D_out[c][0][1][0];
							stream_xi[x] = fftw_3D_out[c][1][1][0];
							break;
						}
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );
				}
				for ( y = 0 ; y < Param->Y_final ; y++ ) {

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );

						switch ( arg.swap_phases ) {
						case 0 :
							stream_xr[x] = fftw_3D_out[c][1][0][0];
							stream_xi[x] = fftw_3D_out[c][1][0][1];
							break;
						case 1 :
							stream_xr[x] = fftw_3D_out[c][0][0][1];
							stream_xi[x] = fftw_3D_out[c][1][0][1];
							break;
						}
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	c = coord2( 0, z, y, x, Param );

						switch ( arg.swap_phases ) {
						case 0 :
							stream_xr[x] = fftw_3D_out[c][1][1][0];
							stream_xi[x] = fftw_3D_out[c][1][1][1];
							break;
						case 1 :
							stream_xr[x] = fftw_3D_out[c][0][1][1];
							stream_xi[x] = fftw_3D_out[c][1][1][1];
							break;
						}
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );
				}
			}
		} break;

		case 4: {
			fftw_hex    *fftw_4D_out = (fftw_hex*) data_out;
if (arg.debug ) fprintf( stderr, "Enter writePipe 4D\n" );

			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );

							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][0][0][0][0];
								stream_xi[x] = fftw_4D_out[c][0][0][0][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][0][0][0];
								stream_xi[x] = fftw_4D_out[c][1][0][0][0];
								break;
							}
						}

						write2file( out_fp, stream_xr, stream_xi, Param->X_final );

						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );

							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][0][0][1][0];
								stream_xi[x] = fftw_4D_out[c][0][0][1][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][1][0][0];
								stream_xi[x] = fftw_4D_out[c][1][1][0][0];
								break;
							}
						}

						write2file( out_fp, stream_xr, stream_xi, Param->X_final );
					}
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
	
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
	
							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][0][1][0][0];
								stream_xi[x] = fftw_4D_out[c][0][1][0][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][0][1][0];
								stream_xi[x] = fftw_4D_out[c][1][0][1][0];
								break;
							}
						}
	
						write2file( out_fp, stream_xr, stream_xi, Param->X_final );
	
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
	
							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][0][1][1][0];
								stream_xi[x] = fftw_4D_out[c][0][1][1][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][1][1][0];
								stream_xi[x] = fftw_4D_out[c][1][1][1][0];
								break;
							}
						}
	
						write2file( out_fp, stream_xr, stream_xi, Param->X_final );
					}
				}

				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );

							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][1][0][0][0];
								stream_xi[x] = fftw_4D_out[c][1][0][0][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][0][0][1];
								stream_xi[x] = fftw_4D_out[c][1][0][0][1];
								break;
							}
						}

						write2file( out_fp, stream_xr, stream_xi, Param->X_final );

						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );

							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][1][0][1][0];
								stream_xi[x] = fftw_4D_out[c][1][0][1][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][1][0][1];
								stream_xi[x] = fftw_4D_out[c][1][1][0][1];
								break;
							}
						}

						write2file( out_fp, stream_xr, stream_xi, Param->X_final );
					}
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
	
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
	
							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][1][1][0][0];
								stream_xi[x] = fftw_4D_out[c][1][1][0][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][0][1][1];
								stream_xi[x] = fftw_4D_out[c][1][0][1][1];
								break;
							}
						}
	
						write2file( out_fp, stream_xr, stream_xi, Param->X_final );
	
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	c = coord2( t, z, y, x, Param );
	
							switch ( arg.swap_phases ) {
							case 0 :
								stream_xr[x] = fftw_4D_out[c][1][1][1][0];
								stream_xi[x] = fftw_4D_out[c][1][1][1][1];
								break;
							case 1 :
								stream_xr[x] = fftw_4D_out[c][0][1][1][1];
								stream_xi[x] = fftw_4D_out[c][1][1][1][1];
								break;
							}
						}
	
						write2file( out_fp, stream_xr, stream_xi, Param->X_final );
					}
				}
			}
		} break;
		default : {
			fprintf( stderr, "SYSTEM ERROR: writePipe switch arg.dim = %d\n", arg.dim ); exit( -1 );
		} break;
	}

	fflush( NULL );
}

void     writeProjPipe( char dir, FILE *out_fp, void* data_out, int  N_iter, param_t* Param, arg_t arg )
{
	int	N;

	int	x, y, z, t;

	float	*stream_xr, *stream_xi;
	float	*stream_yr, *stream_yi;
	float	*stream_zr, *stream_zi;
	float	*stream_tr, *stream_ti;

	stream_xr = (float*) malloc( Param->X_final * sizeof(float) );
	stream_xi = (float*) malloc( Param->X_final * sizeof(float) );

	stream_yr = (float*) malloc( Param->Y_final * sizeof(float) );
	stream_yi = (float*) malloc( Param->Y_final * sizeof(float) );

	stream_zr = (float*) malloc( Param->Z_final * sizeof(float) );
	stream_zi = (float*) malloc( Param->Z_final * sizeof(float) );

	stream_tr = (float*) malloc( Param->T_final * sizeof(float) );
	stream_ti = (float*) malloc( Param->T_final * sizeof(float) );

	switch ( arg.dim ) {
		case 2: {
			if ( dir == 'x' ) {

				fftw_quart    *fftw_2D_xp = (fftw_quart*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_2D_xp[X][0][0];
						stream_xi[x] = fftw_2D_xp[X][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_2D_xp[X][1][0];
						stream_xi[x] = fftw_2D_xp[X][1][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );
				}
			}

			if ( dir == 'y' ) {

				fftw_quart    *fftw_2D_yp = (fftw_quart*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_2D_yp[Y][0][0];
						stream_yi[y] = fftw_2D_yp[Y][1][0];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_2D_yp[Y][0][1];
						stream_yi[y] = fftw_2D_yp[Y][1][1];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
			}
		} break;

		case 3: {
			if ( dir == 'x' ) {

				fftw_oct    *fftw_3D_xp = (fftw_oct*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_3D_xp[X][0][0][0];
						stream_xi[x] = fftw_3D_xp[X][0][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_3D_xp[X][0][1][0];
						stream_xi[x] = fftw_3D_xp[X][0][1][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_3D_xp[X][1][0][0];
						stream_xi[x] = fftw_3D_xp[X][1][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_3D_xp[X][1][1][0];
						stream_xi[x] = fftw_3D_xp[X][1][1][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
			}

			if ( dir == 'y' ) {

				fftw_oct    *fftw_3D_yp = (fftw_oct*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_3D_yp[Y][0][0][0];
						stream_yi[y] = fftw_3D_yp[Y][0][1][0];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_3D_yp[Y][0][0][1];
						stream_yi[y] = fftw_3D_yp[Y][0][1][1];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_3D_yp[Y][1][0][0];
						stream_yi[y] = fftw_3D_yp[Y][1][1][0];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_3D_yp[Y][1][0][1];
						stream_yi[y] = fftw_3D_yp[Y][1][1][1];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
			}

			if ( dir == 'z' ) {

				fftw_oct    *fftw_3D_zp = (fftw_oct*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_3D_zp[Z][0][0][0];
						stream_zi[z] = fftw_3D_zp[Z][1][0][0];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_3D_zp[Z][0][0][1];
						stream_zi[z] = fftw_3D_zp[Z][1][0][1];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_3D_zp[Z][0][1][0];
						stream_zi[z] = fftw_3D_zp[Z][1][1][0];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_3D_zp[Z][0][1][1];
						stream_zi[z] = fftw_3D_zp[Z][1][1][1];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
			}
		} break;

		case 4: {
			if ( dir == 'x' ) {

				fftw_hex    *fftw_4D_xp = (fftw_hex*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][0][0][0][0];
						stream_xi[x] = fftw_4D_xp[X][0][0][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][0][0][1][0];
						stream_xi[x] = fftw_4D_xp[X][0][0][1][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][0][1][0][0];
						stream_xi[x] = fftw_4D_xp[X][0][1][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][0][1][1][0];
						stream_xi[x] = fftw_4D_xp[X][0][1][1][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][1][0][0][0];
						stream_xi[x] = fftw_4D_xp[X][1][0][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][1][0][1][0];
						stream_xi[x] = fftw_4D_xp[X][1][0][1][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][1][1][0][0];
						stream_xi[x] = fftw_4D_xp[X][1][1][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	X = N*Param->X_final + x;
						stream_xr[x] = fftw_4D_xp[X][1][1][1][0];
						stream_xi[x] = fftw_4D_xp[X][1][1][1][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				}
			}

			if ( dir == 'y' ) {

				fftw_hex    *fftw_4D_yp = (fftw_hex*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][0][0][0][0];
						stream_yi[y] = fftw_4D_yp[Y][0][0][1][0];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][0][0][0][1];
						stream_yi[y] = fftw_4D_yp[Y][0][0][1][1];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][0][1][0][0];
						stream_yi[y] = fftw_4D_yp[Y][0][1][1][0];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][0][1][0][1];
						stream_yi[y] = fftw_4D_yp[Y][0][1][1][1];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][1][0][0][0];
						stream_yi[y] = fftw_4D_yp[Y][1][0][1][0];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][1][0][0][1];
						stream_yi[y] = fftw_4D_yp[Y][1][0][1][1];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][1][1][0][0];
						stream_yi[y] = fftw_4D_yp[Y][1][1][1][0];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int	Y = N*Param->Y_final + y;
						stream_yr[y] = fftw_4D_yp[Y][1][1][0][1];
						stream_yi[y] = fftw_4D_yp[Y][1][1][1][1];
					}

					write2file( out_fp, stream_yr, stream_yi, Param->Y_final );

				}
			}

			if ( dir == 'z' ) {

				fftw_hex    *fftw_4D_zp = (fftw_hex*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][0][0][0][0];
						stream_zi[z] = fftw_4D_zp[Z][0][1][0][0];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][0][0][0][1];
						stream_zi[z] = fftw_4D_zp[Z][0][1][0][1];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][0][0][1][0];
						stream_zi[z] = fftw_4D_zp[Z][0][1][1][0];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][0][0][1][1];
						stream_zi[z] = fftw_4D_zp[Z][0][1][1][1];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][1][0][0][0];
						stream_zi[z] = fftw_4D_zp[Z][1][1][0][0];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][1][0][0][1];
						stream_zi[z] = fftw_4D_zp[Z][1][1][0][1];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][1][0][1][0];
						stream_zi[z] = fftw_4D_zp[Z][1][1][1][0];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						int	Z = N*Param->Z_final + z;
						stream_zr[z] = fftw_4D_zp[Z][1][0][1][1];
						stream_zi[z] = fftw_4D_zp[Z][1][1][1][1];
					}

					write2file( out_fp, stream_zr, stream_zi, Param->Z_final );

				}
			}

			if ( dir == 't' ) {

				fftw_hex    *fftw_4D_tp = (fftw_hex*) data_out;

				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][0][0][0][0];
						stream_ti[t] = fftw_4D_tp[T][0][1][0][0];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][0][0][0][1];
						stream_ti[t] = fftw_4D_tp[T][0][1][0][1];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][0][0][1][0];
						stream_ti[t] = fftw_4D_tp[T][0][1][1][0];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][0][0][1][1];
						stream_ti[t] = fftw_4D_tp[T][0][1][1][1];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][1][0][0][0];
						stream_ti[t] = fftw_4D_tp[T][1][1][0][0];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][1][0][0][1];
						stream_ti[t] = fftw_4D_tp[T][1][1][0][1];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][1][0][1][0];
						stream_ti[t] = fftw_4D_tp[T][1][1][1][0];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
				for ( N = 0 ; N < N_iter ; N++ ) {
					for ( t = 0 ; t < Param->T_final ; t++ ) {
						int	T = N*Param->T_final + t;
						stream_tr[t] = fftw_4D_tp[T][1][0][1][1];
						stream_ti[t] = fftw_4D_tp[T][1][1][1][1];
					}

					write2file( out_fp, stream_tr, stream_ti, Param->T_final );

				}
			}
		} break;
		default : {
			fprintf( stderr, "SYSTEM ERROR: writeProjPipe switch arg.dim = %d\n", arg.dim ); exit( -1);
		} break;
	}

}
