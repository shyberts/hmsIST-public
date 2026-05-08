#include "util.h"
#include "args.h"
#include "writepipe.h"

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

	int	x = 0;
	int	y = 0;
	int	z = 0;
	int	t = 0;
	int	u = 0;
	

	static	float	*stream_xr = NULL, *stream_xi = NULL;

	if ( !stream_xr ) stream_xr = (float*) malloc( Param->X_final * sizeof(float) );
	if ( !stream_xi ) stream_xi = (float*) malloc( Param->X_final * sizeof(float) );

	switch ( arg.dim ) {
		case 1: {
			fftw_complex   *fftw_out = ( fftw_complex*) data_out;
			for ( x = 0 ; x < Param->X_final ; x++ ) {

				stream_xr[x] = fftw_out[x][0];
				stream_xi[x] = fftw_out[x][1];
			}

			write2file( out_fp, stream_xr, stream_xi, Param->X_final );

		} break;
		case 2: {
			fftw_quart    *fftw_2D_out = (fftw_quart*) data_out;

			for ( y = 0 ; y < Param->Y_final ; y++ ) {
				for ( x = 0 ; x < Param->X_final ; x++ ) {

					long	c =  coord2( 0, 0, y, x, Param );

					stream_xr[x] = fftw_2D_out[c][0][0];
					stream_xi[x] = fftw_2D_out[c][0][1];
				}

				write2file( out_fp, stream_xr, stream_xi, Param->X_final );

				for ( x = 0 ; x < Param->X_final ; x++ ) {
					long	c =  coord2( 0, 0, y, x, Param );

					stream_xr[x] = fftw_2D_out[c][1][0];
					stream_xi[x] = fftw_2D_out[c][1][1];
				}

				write2file( out_fp, stream_xr, stream_xi, Param->X_final );
			}
		} break;
		case 3: {
			fftw_oct    *fftw_3D_out = (fftw_oct*) data_out;

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c =  coord2( 0, z, y, x, Param );

						stream_xr[x] = fftw_3D_out[c][0][0][0];
						stream_xi[x] = fftw_3D_out[c][0][0][1];

					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c =  coord2( 0, z, y, x, Param );

						stream_xr[x] = fftw_3D_out[c][0][1][0];
						stream_xi[x] = fftw_3D_out[c][0][1][1];

					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );
				}
				for ( y = 0 ; y < Param->Y_final ; y++ ) {

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c =  coord2( 0, z, y, x, Param );

						stream_xr[x] = fftw_3D_out[c][1][0][0];
						stream_xi[x] = fftw_3D_out[c][1][0][1];
					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );

					for ( x = 0 ; x < Param->X_final ; x++ ) {
						long	c =  coord2( 0, z, y, x, Param );

						stream_xr[x] = fftw_3D_out[c][1][1][0];
						stream_xi[x] = fftw_3D_out[c][1][1][1];

					}

					write2file( out_fp, stream_xr, stream_xi, Param->X_final );
				}
			}
		} break;

		case 4: {
			fftw_hex    *fftw_4D_out = (fftw_hex*) data_out;

if (arg.debug ) fprintf( stderr, "Enter writePipe 4D\n" );

		int *d1 = NULL; int *d2 = NULL; int *d3 = NULL; int *d4 = NULL; 
		int *D1_final = NULL; int *D2_final = NULL; int *D3_final = NULL; int *D4_final = NULL; 
		int *D1_init = NULL; int *D2_init = NULL; int *D3_init = NULL; int *D4_init = NULL; 

#define	WRITE_4D( A, B ) \
	for ( *d1 = 0 ; *d1 < *D1_final ; (*d1)++ ) { \
		long	c =  coord2( t, z, y, x, Param ) ; \
\
		stream_xr[*d1] = A; \
		stream_xi[*d1] = B; \
	} \
\

		int 	ord[4];
		int 	rem[4];
fprintf( stderr,"read 2\n");

		ord[1] = Param->order / 1000 ; rem[1] = Param->order % 1000 ;
		ord[2] = rem[1] / 100; rem[2] = rem[1] % 100;
		ord[3] = rem[2] / 10;  ord[4] = rem[3] % 10;

fprintf( stderr,"read 3 ord[1] = %d\n",ord[1]);

		switch (ord[1] ) {
			case 1 : d1 = &x; D1_final = &(Param->X_final); D1_init = &(Param->X_init); break;
			case 2 : d1 = &y; D1_final = &(Param->Y_final); D1_init = &(Param->Y_init); break;
			case 3 : d1 = &z; D1_final = &(Param->Z_final); D1_init = &(Param->Z_init); break;
			case 4 : d1 = &t; D1_final = &(Param->T_final); D1_init = &(Param->T_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D1_final = %d XYZTU %d %d %d %d %d\n", *D1_final, Param->X_final, Param->Y_final, Param->Z_final, Param->T_final, Param->U_final);

		switch (ord[2] ) {
			case 1 : d2 = &x; D2_final = &(Param->X_final); D2_init = &(Param->X_init); break;
			case 2 : d2 = &y; D2_final = &(Param->Y_final); D2_init = &(Param->Y_init); break;
			case 3 : d2 = &z; D2_final = &(Param->Z_final); D2_init = &(Param->Z_init); break;
			case 4 : d2 = &t; D2_final = &(Param->T_final); D2_init = &(Param->T_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D2_final = %d\n", *D2_final);
		switch (ord[3] ) {
			case 1 : d3 = &x; D3_final = &(Param->X_final); D3_init = &(Param->X_init); break;
			case 2 : d3 = &y; D3_final = &(Param->Y_final); D3_init = &(Param->Y_init); break;
			case 3 : d3 = &z; D3_final = &(Param->Z_final); D3_init = &(Param->Z_init); break;
			case 4 : d3 = &t; D3_final = &(Param->T_final); D3_init = &(Param->T_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D3_final = %d\n", *D3_final);
		switch (ord[4] ) {
			case 1 : d4 = &x; D4_final = &(Param->X_final); D4_init = &(Param->X_init); break;
			case 2 : d4 = &y; D4_final = &(Param->Y_final); D4_init = &(Param->Y_init); break;
			case 3 : d4 = &z; D4_final = &(Param->Z_final); D4_init = &(Param->Z_init); break;
			case 4 : d4 = &t; D4_final = &(Param->T_final); D4_init = &(Param->T_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D4_final = %d\n", *D4_final);
fprintf( stderr, "%d %d %d %d\n", *D1_final, *D2_final, *D3_final, *D4_final);



			for ( *d4 = 0 ; *d4 < *D4_final ; (*d4)++ ) {
				for ( *d3 = 0 ; *d3 < *D3_final ; (*d3)++ ) {
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_4D( fftw_4D_out[c][0][0][0][0], fftw_4D_out[c][0][0][0][1] ); 
						WRITE_4D( fftw_4D_out[c][0][0][1][0], fftw_4D_out[c][0][0][1][1] ); 
					}
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_4D( fftw_4D_out[c][0][1][0][0], fftw_4D_out[c][0][1][0][1] ); 
						WRITE_4D( fftw_4D_out[c][0][1][1][0], fftw_4D_out[c][0][1][1][1] ); 
					}
				}
				for ( *d3 = 0 ; *d3 < *D3_final ; (*d3)++ ) {
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_4D( fftw_4D_out[c][1][0][0][0], fftw_4D_out[c][1][0][0][1] ); 
						WRITE_4D( fftw_4D_out[c][1][0][1][0], fftw_4D_out[c][1][0][1][1] ); 
					}
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_4D( fftw_4D_out[c][1][1][0][0], fftw_4D_out[c][1][1][0][1] ); 
						WRITE_4D( fftw_4D_out[c][1][1][1][0], fftw_4D_out[c][1][1][1][1] ); 
					}
				}
	
			}
		} break;
		case 5: {
			fftw_b32    *fftw_5D_out = (fftw_b32*) data_out;

if (arg.debug ) fprintf( stderr, "Enter writePipe 5D\n" );

		long	no_of_zero = 0;

		int *d1 = NULL; int *d2 = NULL; int *d3 = NULL; int *d4 = NULL; int *d5 = NULL;
		int *D1_final = NULL; int *D2_final = NULL; int *D3_final = NULL; int *D4_final = NULL; int *D5_final = NULL;
		int *D1_init = NULL; int *D2_init = NULL; int *D3_init = NULL; int *D4_init = NULL; int *D5_init = NULL;

fprintf( stderr,"read 1\n");
#define	WRITE_5D( A, B ) \
	for ( *d1 = 0 ; *d1 < *D1_final ; (*d1)++ ) { \
		long	c = coord1_32( u, t, z, y, x, Param ); \
\
		if ( !A ) no_of_zero += 1; \
		if ( !B ) no_of_zero += 1; \
		stream_xr[*d1] = A; \
		stream_xi[*d1] = B; \
	} \
\
	write2file( out_fp, stream_xr, stream_xi, *D1_final ); 


		int 	ord[5];
		int 	rem[5];
fprintf( stderr,"read 2\n");

		ord[1] = Param->order / 10000 ; rem[1] = Param->order % 10000 ;
		ord[2] = rem[1] / 1000; rem[2] = rem[1] % 1000;
		ord[3] = rem[2] / 100;  rem[3] = rem[2] % 100;
		ord[4] = rem[3] / 10;   ord[5] = rem[3] % 10;

fprintf( stderr,"read 3 ord[1] = %d\n",ord[1]);

		switch (ord[1] ) {
			case 1 : d1 = &x; D1_final = &(Param->X_final); D1_init = &(Param->X_init); break;
			case 2 : d1 = &y; D1_final = &(Param->Y_final); D1_init = &(Param->Y_init); break;
			case 3 : d1 = &z; D1_final = &(Param->Z_final); D1_init = &(Param->Z_init); break;
			case 4 : d1 = &t; D1_final = &(Param->T_final); D1_init = &(Param->T_init); break;
			case 5 : d1 = &u; D1_final = &(Param->U_final); D1_init = &(Param->U_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D1_final = %d XYZTU %d %d %d %d %d\n", *D1_final, Param->X_final, Param->Y_final, Param->Z_final, Param->T_final, Param->U_final);

		switch (ord[2] ) {
			case 1 : d2 = &x; D2_final = &(Param->X_final); D2_init = &(Param->X_init); break;
			case 2 : d2 = &y; D2_final = &(Param->Y_final); D2_init = &(Param->Y_init); break;
			case 3 : d2 = &z; D2_final = &(Param->Z_final); D2_init = &(Param->Z_init); break;
			case 4 : d2 = &t; D2_final = &(Param->T_final); D2_init = &(Param->T_init); break;
			case 5 : d2 = &u; D2_final = &(Param->U_final); D2_init = &(Param->U_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D2_final = %d\n", *D2_final);
		switch (ord[3] ) {
			case 1 : d3 = &x; D3_final = &(Param->X_final); D3_init = &(Param->X_init); break;
			case 2 : d3 = &y; D3_final = &(Param->Y_final); D3_init = &(Param->Y_init); break;
			case 3 : d3 = &z; D3_final = &(Param->Z_final); D3_init = &(Param->Z_init); break;
			case 4 : d3 = &t; D3_final = &(Param->T_final); D3_init = &(Param->T_init); break;
			case 5 : d3 = &u; D3_final = &(Param->U_final); D3_init = &(Param->U_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D3_final = %d\n", *D3_final);
		switch (ord[4] ) {
			case 1 : d4 = &x; D4_final = &(Param->X_final); D4_init = &(Param->X_init); break;
			case 2 : d4 = &y; D4_final = &(Param->Y_final); D4_init = &(Param->Y_init); break;
			case 3 : d4 = &z; D4_final = &(Param->Z_final); D4_init = &(Param->Z_init); break;
			case 4 : d4 = &t; D4_final = &(Param->T_final); D4_init = &(Param->T_init); break;
			case 5 : d4 = &u; D4_final = &(Param->U_final); D4_init = &(Param->U_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr,"read D3_final = %d\n", *D4_final);
		switch (ord[5] ) {
			case 1 : d5 = &x; D5_final = &(Param->X_final); D5_init = &(Param->X_init); break;
			case 2 : d5 = &y; D5_final = &(Param->Y_final); D5_init = &(Param->Y_init); break;
			case 3 : d5 = &z; D5_final = &(Param->Z_final); D5_init = &(Param->Z_init); break;
			case 4 : d5 = &t; D5_final = &(Param->T_final); D5_init = &(Param->T_init); break;
			case 5 : d5 = &u; D5_final = &(Param->U_final); D5_init = &(Param->U_init); break;
			default: exit( -2 ); break;
		}
fprintf( stderr, "%d %d %d %d %d\n", *D1_final, *D2_final, *D3_final, *D4_final, *D5_final);


		for ( *d5 = 0 ; *d5 < *D5_final ; (*d5)++ ) {
			fprintf(stderr, "*d5 = %d/%d \n", *d5, *D5_final );
			for ( *d4 = 0 ; *d4 < *D4_final ; (*d4)++ ) {
//				fprintf(stderr, "*d4 = %d/%d t = %d/%d\n", *d4, *D4_final, t, (Param->T_final) );
				for ( *d3 = 0 ; *d3 < *D3_final ; (*d3)++ ) {
//					fprintf(stderr, "*d3 = %d/%d z = %d/%d\n", *d3, *D3_final, z, (Param->Z_final) );
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
//						fprintf(stderr, "*d2 = %d/%d y = %d/%d\n", *d2, *D2_final, y, (Param->Y_final) );
						WRITE_5D( fftw_5D_out[c][0][0][0][0][0], fftw_5D_out[c][0][0][0][0][1] ); 
						WRITE_5D( fftw_5D_out[c][0][0][0][1][0], fftw_5D_out[c][0][0][0][1][1] ); 
					}
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
//						fprintf(stderr, "*d2 = %d/%d y = %d/%d\n", *d2, *D2_final, y, (Param->Y_final) );
						WRITE_5D( fftw_5D_out[c][0][0][1][0][0], fftw_5D_out[c][0][0][1][0][1] ); 
						WRITE_5D( fftw_5D_out[c][0][0][1][1][0], fftw_5D_out[c][0][0][1][1][1] ); 
					}
				}
				for ( *d3 = 0 ; *d3 < *D3_final ; (*d3)++ ) {
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_5D( fftw_5D_out[c][0][1][0][0][0], fftw_5D_out[c][0][1][0][0][1] ); 
						WRITE_5D( fftw_5D_out[c][0][1][0][1][0], fftw_5D_out[c][0][1][0][1][1] ); 
					}
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_5D( fftw_5D_out[c][0][1][1][0][0], fftw_5D_out[c][0][1][1][0][1] ); 
						WRITE_5D( fftw_5D_out[c][0][1][1][1][0], fftw_5D_out[c][0][1][1][1][1] ); 
					}
				}
			}
			for ( *d4 = 0 ; *d4 < *D4_final ; (*d4)++ ) {
				for ( *d3 = 0 ; *d3 < *D3_final ; (*d3)++ ) {
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_5D( fftw_5D_out[c][1][0][0][0][0], fftw_5D_out[c][1][0][0][0][1] ); 
						WRITE_5D( fftw_5D_out[c][1][0][0][1][0], fftw_5D_out[c][1][0][0][1][1] ); 
					}
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_5D( fftw_5D_out[c][1][0][1][0][0], fftw_5D_out[c][1][0][1][0][1] ); 
						WRITE_5D( fftw_5D_out[c][1][0][1][1][0], fftw_5D_out[c][1][0][1][1][1] ); 
					}
				}
				for ( *d3 = 0 ; *d3 < *D3_final ; (*d3)++ ) {
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_5D( fftw_5D_out[c][1][1][0][0][0], fftw_5D_out[c][1][1][0][0][1] ); 
						WRITE_5D( fftw_5D_out[c][1][1][0][1][0], fftw_5D_out[c][1][1][0][1][1] ); 
					}
					for ( *d2 = 0 ; *d2 < *D2_final ; (*d2)++ ) {
						WRITE_5D( fftw_5D_out[c][1][1][1][0][0], fftw_5D_out[c][1][1][1][0][1] ); 
						WRITE_5D( fftw_5D_out[c][1][1][1][1][0], fftw_5D_out[c][1][1][1][1][1] ); 
					}
				}
			} }

fprintf( stderr ," number of zeros = %ld\n", no_of_zero);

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
