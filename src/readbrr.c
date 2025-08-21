#include "util.h"

#include "args.h"
#include "bruker.h"

void    readBrr( FILE *in_fp, void* data_in, bruker_t* Bruker, param_t* Param, arg_t arg, sampling_t* Sampling)
{
        int     i, k, n;
        int     d, x, y, z, t;
	int	x_start;
	int	d_start;
        int     q, nr = 0;

	double	first_point = 0.0;

	static	int	*Count = NULL;

	if ( !Count ) Count = (int*) malloc( Param->ft_end * sizeof( int ) );

	switch ( arg.dim ) {
		case 1: {
                        fftw_complex	*fftw_in = (fftw_complex*) data_in;

			long	x_Nblock =  Bruker->X_final/Bruker->X_xdim;
			long	d_Nblock =  Bruker->D_final/Bruker->D_xdim;
	
			long	smx_int = (long) ( Bruker->D_xdim * Bruker->X_xdim );
			long	smx_bytes = (long) ( smx_int * sizeof(int) );
                        int	*smx_r;

			smx_r = (int*) malloc( (size_t) smx_bytes );

			for ( x_start = 0 ; x_start < Bruker->X_final ; x_start += Bruker->X_xdim ) {
				long	x_block =  x_start/Bruker->X_xdim;

				for ( d_start = 0 ; d_start < Bruker->D_final ; d_start += Bruker->D_xdim ) {
					long	d_block =  d_start/Bruker->D_xdim;

					long	start_pos = (long) (x_block*d_Nblock + d_block) * smx_bytes;

					fseek( in_fp, (long) start_pos, SEEK_SET );
						
					n = fread( smx_r, sizeof( int ), smx_int, in_fp );
					if ( n != smx_int ) fprintf( stderr, "input error!\n" );

					for ( x = x_start ;  x < (x_start+Bruker->X_xdim) ; x += 1 ) {
						for ( d = d_start ;  d < (d_start+Bruker->D_xdim) ; d += 1 ) {

							int	i = ((x-x_start)*Bruker->D_xdim + (d-d_start));
							int	k = d*Param->twoX_final + (x/2);

							if ( x%2 == 0 ) fftw_in[k][0] = ((float) smx_r[i]) /arg.def;
							if ( x%2 == 1 ) fftw_in[k][1] = ((float) smx_r[i]) /arg.def;
						}
					}
				}
			}
			
			for ( d = 0 ; d < Bruker->D_final ; d += 1 ) {
				int	k;
				for ( i = Param->X_final ; i < Param->twoX_final ; i++ ) k = d*Param->twoX_final + i, setS_1D( fftw_in[k], 0.0 );
				k = d*Param->twoX_final;
				multS_1D( fftw_in[k], arg.X_correct );
			}

			free( smx_r);

		} break;

#if (0)
		case 2: {
                        fftw_quart      *fftw_2D_in = (fftw_quart*) data_in;

                        float   quart[4];

			if ( Sampling ) {
				if ( arg.start_zero ) for ( i = 0 ; i < Param->fn_end ; i++ )  setS_2D( fftw_2D_in[Sampling->missing.v[i]], 0.0 );

				for ( i = 0 ; i < Param->fn_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < N_init+Sampling->reject.n ; q++ ) {
					int	eq = Sampling->obtained.v[q];
					n = fread( quart, sizeof( float ), 4, in_fp );
					if ( n != 4 ) fprintf( stderr, "input error!\n" );
					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
						nr += 1;
					}
					else {
						if ( !q ) first_point = sqrt( quart[0]*quart[0] + quart[1]*quart[1] +
									      quart[2]*quart[2] + quart[3]*quart[3] );
	
						int	sign = +1;
						if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
	
						if ( !Count[eq] ) {
							if ( !arg.swap_phases ) {
								fftw_2D_in[eq][0][0] = sign* quart[0] / arg.def;
								fftw_2D_in[eq][0][1] = sign* quart[1] / arg.def;
								fftw_2D_in[eq][1][0] = sign* quart[2] / arg.def;
								fftw_2D_in[eq][1][1] = sign* quart[3] / arg.def;
							}
							else if ( arg.swap_phases ) {
								int	dividend = 1000;
								int	order_div = arg.swap_phases;
								int	order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_2D_in[eq][0][0] = sign* quart[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_2D_in[eq][1][0] = sign* quart[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_2D_in[eq][0][1] = sign* quart[order_div] / arg.def;
									order_div = order_mod;
								fftw_2D_in[eq][1][1] = sign* quart[order_div] / arg.def;
							}
						}
						else {
							if ( !arg.swap_phases ) {
								fftw_2D_in[eq][0][0] += sign* quart[0] / arg.def;
								fftw_2D_in[eq][0][1] += sign* quart[1] / arg.def;
								fftw_2D_in[eq][1][0] += sign* quart[2] / arg.def;
								fftw_2D_in[eq][1][1] += sign* quart[3] / arg.def;
							}
							else if ( arg.swap_phases ) {
								fftw_2D_in[eq][0][0] += sign* quart[0] / arg.def;
								fftw_2D_in[eq][1][0] += sign* quart[1] / arg.def;
								fftw_2D_in[eq][0][1] += sign* quart[2] / arg.def;
								fftw_2D_in[eq][1][1] += sign* quart[3] / arg.def;
							}
						}
						Count[eq] += 1;
					}
				}

				for ( i = 0 ; i < Param->fn_end ; i++ ) if ( Count[i] > 1 ) divS_2D( fftw_2D_in[i], ((double)Count[i]) );

			}
			else /* Standard */ {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	sign = +1;

						int	c = coord2( 0, 0, y, x, Param );

						n = fread( quart, sizeof( float ), 4, in_fp );
						if ( n != 4 ) fprintf( stderr, "input error!\n" );

						if ( !c ) first_point = sqrt( quart[0]*quart[0] + quart[1]*quart[1] +
									      quart[2]*quart[2] + quart[3]*quart[3] );
	
//#TODO						if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
		
						if ( !arg.swap_phases ) {
							fftw_2D_in[c][0][0] = sign* quart[0] / arg.def;
							fftw_2D_in[c][0][1] = sign* quart[1] / arg.def;
							fftw_2D_in[c][1][0] = sign* quart[2] / arg.def;
							fftw_2D_in[c][1][1] = sign* quart[3] / arg.def;
						}
						else if ( arg.swap_phases ) {
							fftw_2D_in[c][0][0] = sign* quart[0] / arg.def;
							fftw_2D_in[c][1][0] = sign* quart[1] / arg.def;
							fftw_2D_in[c][0][1] = sign* quart[2] / arg.def;
							fftw_2D_in[c][1][1] = sign* quart[3] / arg.def;
						}
					}
				}
			}

			for ( y = Param->Y_final ; y < Param->twoY_final ; y++ ) {
				for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_2D( fftw_2D_in[coord2( 0, 0, y, x, Param )], 0.0 );
			}

//#???			for ( y = 0 ; y < Param->Y_final ; y++ ) {
//#???				for ( x = Param->X_final ; x < Param->twoX_final ; x++ ) setS_2D( fftw_2D_in[coord2( 0, 0, y, x, Param )], 0.0 );
//#???			}

			for ( y = 0 ; y < Param->Y_final ; y++ ) multS_2D( fftw_2D_in[coord2( 0, 0, y, 0, Param )], arg.X_correct );
			for ( x = 0 ; x < Param->X_final ; x++ ) multS_2D( fftw_2D_in[coord2( 0, 0, 0, x, Param )], arg.Y_correct );

		} break;

		case 3: {
                        fftw_oct      *fftw_3D_in = (fftw_oct*) data_in;

			float	oct[8];

			if ( Sampling ) {

				if ( arg.start_zero ) for ( i = 0 ; i < Param->fn_end ; i++ ) setS_3D( fftw_3D_in[Sampling->missing.v[i]], 0.0 );

				for ( i = 0 ; i < Param->fn_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < N_init+Sampling->reject.n ; q++ ) {
					int	eq = Sampling->obtained.v[q];
					n = fread( oct, sizeof( float ), 8, in_fp );
					if ( n != 8 ) fprintf( stderr, "input error!\n" );
					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
						nr += 1;
					}
					else {
						if ( !q ) first_point = sqrt( oct[0]*oct[0] + oct[1]*oct[1] +
									      oct[2]*oct[2] + oct[3]*oct[3] +
									      oct[4]*oct[4] + oct[5]*oct[5] +
									      oct[6]*oct[6] + oct[7]*oct[7] );

						int	sign = +1;
						if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;

						if ( !Count[eq] ) {
							if ( !arg.swap_phases ) {
								fftw_3D_in[eq][0][0][0] = sign* oct[0] / arg.def;
								fftw_3D_in[eq][0][0][1] = sign* oct[1] / arg.def;
								fftw_3D_in[eq][0][1][0] = sign* oct[2] / arg.def;
								fftw_3D_in[eq][0][1][1] = sign* oct[3] / arg.def;
								fftw_3D_in[eq][1][0][0] = sign* oct[4] / arg.def;
								fftw_3D_in[eq][1][0][1] = sign* oct[5] / arg.def;
								fftw_3D_in[eq][1][1][0] = sign* oct[6] / arg.def;
								fftw_3D_in[eq][1][1][1] = sign* oct[7] / arg.def;
							}
							else if ( arg.swap_phases ) {
								int	dividend = 10000000;
								int	order_div = arg.swap_phases;
								int	order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][0][0][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][0][0][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][0][1][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][0][1][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][1][0][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][1][0][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][1][1][0] = sign* oct[order_div] / arg.def;
									order_div = order_mod; 
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[eq][1][1][1] = sign* oct[order_div] / arg.def;

//						fprintf( stderr, "/n" );
//								exit;
							}
						}
						else {
							if ( !arg.swap_phases ) {
								fftw_3D_in[eq][0][0][0] += sign* oct[0] / arg.def;
								fftw_3D_in[eq][0][0][1] += sign* oct[1] / arg.def;
								fftw_3D_in[eq][0][1][0] += sign* oct[2] / arg.def;
								fftw_3D_in[eq][0][1][1] += sign* oct[3] / arg.def;
								fftw_3D_in[eq][1][0][0] += sign* oct[4] / arg.def;
								fftw_3D_in[eq][1][0][1] += sign* oct[5] / arg.def;
								fftw_3D_in[eq][1][1][0] += sign* oct[6] / arg.def;
								fftw_3D_in[eq][1][1][1] += sign* oct[7] / arg.def;
							}
							else if ( arg.swap_phases ) {
								fftw_3D_in[eq][0][0][0] += sign* oct[0] / arg.def;
								fftw_3D_in[eq][1][0][0] += sign* oct[1] / arg.def;
								fftw_3D_in[eq][0][1][0] += sign* oct[2] / arg.def;
								fftw_3D_in[eq][1][1][0] += sign* oct[3] / arg.def;
								fftw_3D_in[eq][0][0][1] += sign* oct[4] / arg.def;
								fftw_3D_in[eq][1][0][1] += sign* oct[5] / arg.def;
								fftw_3D_in[eq][0][1][1] += sign* oct[6] / arg.def;
								fftw_3D_in[eq][1][1][1] += sign* oct[7] / arg.def;
							}
						}
						Count[eq] += 1;
					}
				}
			}
			else /* Standard */ {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int	sign = +1;

							int	c = coord2( 0, z, y, x, Param );

							n = fread( oct, sizeof( float ), 8, in_fp );
							if ( n != 8 ) fprintf( stderr, "input error: is %d, should be %d, %d/%d/%d !\n", n, 8, z, y, x );

							if ( !c ) first_point = sqrt( oct[0]*oct[0] + oct[1]*oct[1] +
										      oct[2]*oct[2] + oct[3]*oct[3] +
										      oct[0]*oct[0] + oct[1]*oct[1] +
										      oct[2]*oct[2] + oct[3]*oct[3] );
	
//#TODO							if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
		
							if ( !arg.swap_phases ) {
								fftw_3D_in[c][0][0][0] = sign* oct[0] / arg.def;
								fftw_3D_in[c][0][0][1] = sign* oct[1] / arg.def;
								fftw_3D_in[c][0][1][0] = sign* oct[2] / arg.def;
								fftw_3D_in[c][0][1][1] = sign* oct[3] / arg.def;
								fftw_3D_in[c][1][0][0] = sign* oct[4] / arg.def;
								fftw_3D_in[c][1][0][1] = sign* oct[5] / arg.def;
								fftw_3D_in[c][1][1][0] = sign* oct[6] / arg.def;
								fftw_3D_in[c][1][1][1] = sign* oct[7] / arg.def;
							}
							else if ( arg.swap_phases ) {
								int	dividend = 10000000;
								int	order_div = arg.swap_phases;
								int	order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][0][0][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][0][0][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][0][1][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][0][1][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][1][0][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][1][0][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][1][1][0] = sign* oct[order_div] / arg.def;
									order_div = order_mod; 
//						fprintf( stderr, "'%d'", order_div );
								fftw_3D_in[c][1][1][1] = sign* oct[order_div] / arg.def;

//						fprintf( stderr, "/n" );
//								exit;
							}
						}
					}
				}
			}

			for ( i = 0 ; i < Param->fn_end ; i++ ) if ( Count[i] > 1 ) divS_3D( fftw_3D_in[i], ((double)Count[i]) );

			for ( z = Param->Z_final ; z < Param->twoZ_final ; z++ ) {
				for ( y = 0 ; y < Param->twoY_final ; y++ ) {
					for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_3D( fftw_3D_in[coord2( 0, z, y, x, Param )], 0.0 );
				}
			}

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = Param->Y_final ; y < Param->twoY_final ; y++ ) {
					for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_3D( fftw_3D_in[coord2( 0, z, y, x, Param )], 0.0 );
				}

				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = Param->X_final ; x < Param->twoX_final ; x++ ) setS_3D( fftw_3D_in[coord2( 0, z, y, x, Param )], 0.0 );
				}
			}

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) multS_3D( fftw_3D_in[coord2( 0, z, y, 0, Param )], arg.X_correct );
			}

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( x = 0 ; x < Param->X_final ; x++ ) multS_3D( fftw_3D_in[coord2( 0, z, 0, x, Param )], arg.Y_correct );
			}

			for ( y = 0 ; y < Param->Y_final ; y++ ) {
				for ( x = 0 ; x < Param->X_final ; x++ ) multS_3D( fftw_3D_in[coord2( 0, 0, y, x, Param )], arg.Z_correct );
			}

		} break;

		case 4: {
                        fftw_hex      *fftw_4D_in = (fftw_hex*) data_in;

			float	hex[16];

			if ( Sampling ) {

				if ( arg.start_zero ) for ( i = 0 ; i < Param->fn_end ; i++ ) setS_4D( fftw_4D_in[Sampling->missing.v[i]], 0.0 );

				for ( i = 0 ; i < Param->fn_end ; i++ ) Count[i] = 0;
	
				for ( q = 0 ; q < N_init+Sampling->reject.n ; q++ ) {
					int	eq = Sampling->obtained.v[q];
					n = fread( hex, sizeof( float ), 16, in_fp );
					if ( n != 16 ) fprintf( stderr, "input error!\n" );
					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
						nr += 1;
					}
					else {
						if ( !q ) first_point = sqrt( hex[0]*hex[0] + hex[1]*hex[1] +
									      hex[2]*hex[2] + hex[3]*hex[3] +
									      hex[4]*hex[4] + hex[5]*hex[5] +
									      hex[6]*hex[6] + hex[7]*hex[7] +
									      hex[8]*hex[8] + hex[9]*hex[9] +
									    hex[10]*hex[10] + hex[11]*hex[11] +
									    hex[12]*hex[12] + hex[13]*hex[13] +
									    hex[14]*hex[14] + hex[15]*hex[15] );
	
						int	sign = +1;
						if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;

						if ( !Count[eq] ) {
							if ( !arg.swap_phases ) {
								fftw_4D_in[eq][0][0][0][0] = sign* hex[0] / arg.def;
								fftw_4D_in[eq][0][0][0][1] = sign* hex[1] / arg.def;
								fftw_4D_in[eq][0][0][1][0] = sign* hex[2] / arg.def;
								fftw_4D_in[eq][0][0][1][1] = sign* hex[3] / arg.def;
								fftw_4D_in[eq][0][1][0][0] = sign* hex[4] / arg.def;
								fftw_4D_in[eq][0][1][0][1] = sign* hex[5] / arg.def;
								fftw_4D_in[eq][0][1][1][0] = sign* hex[6] / arg.def;
								fftw_4D_in[eq][0][1][1][1] = sign* hex[7] / arg.def;
								fftw_4D_in[eq][1][0][0][0] = sign* hex[8] / arg.def;
								fftw_4D_in[eq][1][0][0][1] = sign* hex[9] / arg.def;
								fftw_4D_in[eq][1][0][1][0] = sign* hex[10] / arg.def;
								fftw_4D_in[eq][1][0][1][1] = sign* hex[11] / arg.def;
								fftw_4D_in[eq][1][1][0][0] = sign* hex[12] / arg.def;
								fftw_4D_in[eq][1][1][0][1] = sign* hex[13] / arg.def;
								fftw_4D_in[eq][1][1][1][0] = sign* hex[14] / arg.def;
								fftw_4D_in[eq][1][1][1][1] = sign* hex[15] / arg.def;
							}
							else if ( arg.swap_phases ) {
								fftw_4D_in[eq][0][0][0][0] = sign* hex[0] / arg.def;
								fftw_4D_in[eq][1][0][0][0] = sign* hex[1] / arg.def;
								fftw_4D_in[eq][0][1][0][0] = sign* hex[2] / arg.def;
								fftw_4D_in[eq][1][1][0][0] = sign* hex[3] / arg.def;
								fftw_4D_in[eq][0][0][1][0] = sign* hex[4] / arg.def;
								fftw_4D_in[eq][1][0][1][0] = sign* hex[5] / arg.def;
								fftw_4D_in[eq][0][1][1][0] = sign* hex[6] / arg.def;
								fftw_4D_in[eq][1][1][1][0] = sign* hex[7] / arg.def;
								fftw_4D_in[eq][0][0][0][1] = sign* hex[8] / arg.def;
								fftw_4D_in[eq][1][0][0][1] = sign* hex[9] / arg.def;
								fftw_4D_in[eq][0][1][0][1] = sign* hex[10] / arg.def;
								fftw_4D_in[eq][1][1][0][1] = sign* hex[11] / arg.def;
								fftw_4D_in[eq][0][0][1][1] = sign* hex[12] / arg.def;
								fftw_4D_in[eq][1][0][1][1] = sign* hex[13] / arg.def;
								fftw_4D_in[eq][0][1][1][1] = sign* hex[14] / arg.def;
								fftw_4D_in[eq][1][1][1][1] = sign* hex[15] / arg.def;

							}
						}
						else {
							if ( !arg.swap_phases ) {
								fftw_4D_in[eq][0][0][0][0] += sign* hex[0] / arg.def;
								fftw_4D_in[eq][0][0][0][1] += sign* hex[1] / arg.def;
								fftw_4D_in[eq][0][0][1][0] += sign* hex[2] / arg.def;
								fftw_4D_in[eq][0][0][1][1] += sign* hex[3] / arg.def;
								fftw_4D_in[eq][0][1][0][0] += sign* hex[4] / arg.def;
								fftw_4D_in[eq][0][1][0][1] += sign* hex[5] / arg.def;
								fftw_4D_in[eq][0][1][1][0] += sign* hex[6] / arg.def;
								fftw_4D_in[eq][0][1][1][1] += sign* hex[7] / arg.def;
								fftw_4D_in[eq][1][0][0][0] += sign* hex[8] / arg.def;
								fftw_4D_in[eq][1][0][0][1] += sign* hex[9] / arg.def;
								fftw_4D_in[eq][1][0][1][0] += sign* hex[10] / arg.def;
								fftw_4D_in[eq][1][0][1][1] += sign* hex[11] / arg.def;
								fftw_4D_in[eq][1][1][0][0] += sign* hex[12] / arg.def;
								fftw_4D_in[eq][1][1][0][1] += sign* hex[13] / arg.def;
								fftw_4D_in[eq][1][1][1][0] += sign* hex[14] / arg.def;
								fftw_4D_in[eq][1][1][1][1] += sign* hex[15] / arg.def;
							}
							else if ( arg.swap_phases ) {
								fftw_4D_in[eq][0][0][0][0] += sign* hex[0] / arg.def;
								fftw_4D_in[eq][1][0][0][0] += sign* hex[1] / arg.def;
								fftw_4D_in[eq][0][1][0][0] += sign* hex[2] / arg.def;
								fftw_4D_in[eq][1][1][0][0] += sign* hex[3] / arg.def;
								fftw_4D_in[eq][0][0][1][0] += sign* hex[4] / arg.def;
								fftw_4D_in[eq][1][0][1][0] += sign* hex[5] / arg.def;
								fftw_4D_in[eq][0][1][1][0] += sign* hex[6] / arg.def;
								fftw_4D_in[eq][1][1][1][0] += sign* hex[7] / arg.def;
								fftw_4D_in[eq][0][0][0][1] += sign* hex[8] / arg.def;
								fftw_4D_in[eq][1][0][0][1] += sign* hex[9] / arg.def;
								fftw_4D_in[eq][0][1][0][1] += sign* hex[10] / arg.def;
								fftw_4D_in[eq][1][1][0][1] += sign* hex[11] / arg.def;
								fftw_4D_in[eq][0][0][1][1] += sign* hex[12] / arg.def;
								fftw_4D_in[eq][1][0][1][1] += sign* hex[13] / arg.def;
								fftw_4D_in[eq][0][1][1][1] += sign* hex[14] / arg.def;
								fftw_4D_in[eq][1][1][1][1] += sign* hex[15] / arg.def;
							}
						}
						Count[eq] += 1;
					}
				}
			}

			for ( i = 0 ; i < Param->fn_end ; i++ ) if ( Count[i] > 1 ) divS_4D( fftw_4D_in[i], ((double) Count[i]) );

			for ( t = Param->T_final ; t < Param->twoT_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->twoY_final ; y++ ) {
						for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_4D( fftw_4D_in[coord2( t, z, y, x, Param )], 0.0 );
					}
				}
			}

			for ( t = 0 ; t < Param->T_final ; t++ ) {

				for ( z = Param->Z_final ; z < Param->twoZ_final ; z++ ) {
					for ( y = 0 ; y < Param->twoY_final ; y++ ) {
						for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_4D( fftw_4D_in[coord2( t, z, y, x, Param )], 0.0 );
					}
				}

				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = Param->Y_final ; y < Param->twoY_final ; y++ ) {
						for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_4D( fftw_4D_in[coord2( t, z, y, x, Param )], 0.0 );
					}

					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						for ( x = Param->X_final ; x < Param->twoX_final ; x++ ) setS_4D( fftw_4D_in[coord2( t, z, y, x, Param )], 0.0 );
					}
				}
			}

			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) multS_4D( fftw_4D_in[coord2( t, z, y, 0, Param )], arg.X_correct );
				}
			}

			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) multS_4D( fftw_4D_in[coord2( t, z, 0, x, Param )], arg.Y_correct );
				}
			}

			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) multS_4D( fftw_4D_in[coord2( t, 0, y, x, Param )], arg.Z_correct );
				}
			}

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) multS_4D( fftw_4D_in[coord2( 0, z, y, x, Param )], arg.T_correct );
				}
			}

		} break;
#endif
	}

}

