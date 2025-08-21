#include "util.h"

#include "args.h"

void    readPhf( FILE *in_fp, void* data_in, int *N_init, param_t* Param, arg_t arg, sampling_t* Sampling)
{
        int     i, n;
        int     x, y, z, t;
        int     q, qq, nr = 0;
	static int	q_null = 0;
	double	first_point = 0.0;

	static	int	*Count = NULL;

if ( arg.debug ) fprintf( stderr, "Enter readPhf!\n" );

	if ( !Count ) Count = (int*) malloc( Param->ft_end * sizeof( int ) );


	switch ( arg.dim ) {
		case 1: {
                        fftw_complex    *fftw_in = (fftw_complex*) data_in;

                        float           *stream_r, *stream_i;
                        stream_r = (float*) malloc( 100*Param->X_final * sizeof(float) );
                        stream_i = (float*) malloc( 100*Param->X_final * sizeof(float) );

			if ( Sampling ) {
				n = fread( stream_r, sizeof( float ), q_null, in_fp );
				if ( n != q_null ) {
					fprintf( stderr, "read error!\n" );
					fprintf( stderr, "n = fread( stream_r ), n = %d, q_null = %d\n", n, q_null );
					exit(1);
				}
				n = fread( stream_i, sizeof( float ), q_null, in_fp );
				if ( n != q_null ) {
					fprintf( stderr, "read error!\n" );
					fprintf( stderr, "n = fread( stream_i ), n = %d, q_null = %d\n", n, q_null );
					exit(1);
				}

				if ( arg.start_zero ) for ( i = 0 ; i < Param->ft_end ; i++ ) setS_1D( fftw_in[Sampling->missing.v[i]], 0.0 );

				for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < q_null+Sampling->reject.n ; q++ ) {
					int	eq = Sampling->obtained.v[q];
					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
						nr += 1;
						}
					else {
						if ( !q ) first_point = sqrt( stream_r[0]*stream_r[0] + stream_i[1]*stream_i[1] );
		
						int	sign = +1;
						if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
	
						if ( !Count[eq] ) {
							fftw_in[eq][0] = sign* stream_r[q] / arg.def;
							fftw_in[eq][1] = sign* stream_i[q] / arg.def;
						}
						else {
							fftw_in[eq][0] += sign* stream_r[q] / arg.def;
							fftw_in[eq][1] += sign* stream_i[q] / arg.def;
						}

						Count[eq] += 1;

					}
				}

				qq = 0;

				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 )  divS_1D( fftw_in[i], ((double)Count[i]) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] )  qq+= 1;

				*N_init = qq;

			}
			else /*Standard*/ {
				n = fread( stream_r, sizeof( float ), Param->X_final, in_fp );
				if ( n != Param->X_final ) {
					fprintf( stderr, "read error!\n" );
					fprintf( stderr, "n = fread( stream_r ), n = %d, Param->X_final = %d\n", n, Param->X_final );
					exit(1);
				}
				n = fread( stream_i, sizeof( float ), Param->X_final, in_fp );
				if ( n != Param->X_final ) {
					fprintf( stderr, "read error!\n" );
					fprintf( stderr, "n = fread( stream_i ), n = %d, q_null = %d\n", n, q_null );
					exit(1);
				}

				for ( i = 0 ; i < Param->X_final ; i++ ) {
					fftw_in[i][0] = stream_r[i] / arg.def;
					fftw_in[i][1] = stream_i[i] / arg.def;
				}

			}


			if ( arg.ve ) {
				fftw_in[0][0] *= 2; fftw_in[0][1] = 0.0;
				for ( i = 1 ; i < Param->X_final ; i++ ) setcnj_1D( fftw_in[i], fftw_in[Param->twoX_final-i] );
				setS_1D( fftw_in[Param->X_final], 0.0 );
			}
			else {
				for ( i = Param->X_final ; i < Param->twoX_final ; i++ ) setS_1D( fftw_in[i], 0.0 );
			}


			multS_1D( fftw_in[0], arg.X_correct );



			free( stream_r);
			free( stream_i);


		} break;

		case 2: {

                        fftw_quart      *fftw_2D_in = (fftw_quart*) data_in;

                        float   quart[4];
			int	q_max = Sampling ? *N_init+Sampling->reject.n : *N_init;

			if ( Sampling ) {
				if ( arg.start_zero ) for ( i = 0 ; i < Param->ft_end ; i++ ) 
					setS_2D( fftw_2D_in[Sampling->missing.v[i]], 0.0 );

				for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < q_max; q++ ) {
					int	eq = Sampling->obtained.v[q];
					n = fread( quart, sizeof( float ), 4, in_fp );
					if ( n != 4 ) {
						fprintf( stderr, "read error!\n" );
						fprintf( stderr, "attempt to read beyond the size of the input file\n" );
						exit(1);
					}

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

				qq = 0;

				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_2D( fftw_2D_in[i], ((double)Count[i]) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] ) qq += 1;

				*N_init = qq;

			}
			else /* Standard */ {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int	sign = +1;

						int	c = coord2( 0, 0, y, x, Param );

						n = fread( quart, sizeof( float ), 4, in_fp );
						if ( n != 4 ) {
							fprintf( stderr, "read error!\n" );
							fprintf( stderr, "n = fread( quart ), n = %d should be 4\n", n );
							exit(1);
						}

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

				for ( y = Param->Y_final ; y < Param->twoY_final ; y++ ) {
					for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_2D( fftw_2D_in[coord2( 0, 0, y, x, Param )], 0.0 );
				}

			}

			for ( y = 0 ; y < Param->Y_final ; y++ ) multS_2D( fftw_2D_in[coord2( 0, 0, y, 0, Param )], arg.X_correct );
			for ( x = 0 ; x < Param->X_final ; x++ ) multS_2D( fftw_2D_in[coord2( 0, 0, 0, x, Param )], arg.Y_correct );

		} break;

		case 3: {
                        fftw_oct      *fftw_3D_in = (fftw_oct*) data_in;

			float	oct[8];
			int	q_max = Sampling ? *N_init+Sampling->reject.n : *N_init;

			if ( Sampling ) {

				if ( arg.start_zero ) for ( i = 0 ; i < Param->ft_end ; i++ )
					setS_3D( fftw_3D_in[Sampling->missing.v[i]], 0.0 );

				for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

				for ( q = 0 ; q < q_max ; q++ ) {
					int	eq = Sampling->obtained.v[q];
					n = fread( oct, sizeof( float ), 8, in_fp );
					if ( n != 8 ) {
						fprintf( stderr, "read error!\n" );
						fprintf( stderr, "n = fread( oct ), n = %d should be 8\n", n );
						exit(1);
					}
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
								fftw_3D_in[eq][0][0][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][0][0][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][0][1][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][0][1][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][1][0][0] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][1][0][1] = sign* oct[order_div] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][1][1][0] = sign* oct[order_div] / arg.def;
									order_div = order_mod; 
								fftw_3D_in[eq][1][1][1] = sign* oct[order_div] / arg.def;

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

				qq = 0;

				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_3D( fftw_3D_in[i], ((double)Count[i]) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] ) qq += 1;

				*N_init = qq;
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

			for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_3D( fftw_3D_in[i], ((double)Count[i]) );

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

				if ( arg.start_zero ) for ( i = 0 ; i < Param->ft_end ; i++ ) setS_4D( fftw_4D_in[Sampling->missing.v[i]], 0.0 );

				for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;
	
				for ( q = 0 ; q < q_null+Sampling->reject.n ; q++ ) {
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

			for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_4D( fftw_4D_in[i], ((double)Count[i]) );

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
	}

if ( arg.debug ) fprintf( stderr, "Exit readPhf!\n" );

}

void    readPhfDirect( FILE *in_fp, void* data_in, int *N_init, param_t* Param, arg_t arg, sampling_t* Sampling)
{
        int     i, n;
        int     x, y, z, t;
        int     q;

	double	first_point = 0.0;

	static	int	*Count = NULL;
	if ( !Count ) Count = (int*) malloc( Param->ft_end * sizeof( int ) );

	switch ( arg.dim ) {
		case 3: {

			int	zphase;
                        fftw_oct      *fftw_3D_in = (fftw_oct*) data_in;

                        float   quart[4][Param->X_final];
			int qq = 0;
			int r_nr = 0;
			int i_nr = 0;
			int q_max = Sampling ? (*N_init+Sampling->reject.n)*Param->X_final : *N_init*Param->X_final ;

			if ( arg.start_zero ) for ( i = 0 ; i < Param->ft_end ; i++ )  setS_3D( fftw_3D_in[Sampling->missing.v[i]], 0.0 );
			for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

			if ( Sampling ) for ( q = 0 ; q < q_max ; q+= Param->X_final ) {

				for ( zphase = 0; zphase < 2; zphase++ ) {


					n = fread( quart, sizeof( float ), 4*Param->X_final, in_fp );
					if ( n != 4*Param->X_final ) fprintf( stderr, "input error!\n" );

					for ( x = 0 ; x < Param->X_final ; x+= 1 ) {

			if ( ( zphase == 0 && r_nr < Sampling->reject.n && Sampling->reject.v[r_nr] == q+x ) ||
			     ( zphase == 1 && i_nr < Sampling->reject.n && Sampling->reject.v[i_nr] == q+x ) ) {
								 if ( zphase == 0 ) r_nr += 1;
								 if ( zphase == 1 ) i_nr += 1;
						}
						else {
							int	sign = +1;
							int	eq = Sampling->obtained.v[q+x];


							if ( !eq ) first_point+= sqrt( quart[0][x]*quart[0][x] +
										       quart[1][x]*quart[1][x] +
										       quart[2][x]*quart[2][x] +
										       quart[3][x]*quart[3][x] );
	
							if ( !zphase ) {
								if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
								if ( !Count[eq] ) setS_3D( fftw_3D_in[eq], 0.0 );
							}
							if ( !arg.swap_phases ) {
								fftw_3D_in[eq][zphase][0][0] += sign* quart[0][x] / arg.def;
								fftw_3D_in[eq][zphase][0][1] += sign* quart[1][x] / arg.def;
								fftw_3D_in[eq][zphase][1][0] += sign* quart[2][x] / arg.def;
								fftw_3D_in[eq][zphase][1][1] += sign* quart[3][x] / arg.def;
							}
							else if ( arg.swap_phases ) {
								exit( 2 );
								int	dividend = 10000000;
								int	order_div = arg.swap_phases;
								int	order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								if ( !zphase ) fftw_3D_in[eq][0][0][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								if ( !zphase ) fftw_3D_in[eq][0][1][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								if ( !zphase ) fftw_3D_in[eq][0][0][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								if ( !zphase ) fftw_3D_in[eq][0][1][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								if ( zphase ) fftw_3D_in[eq][1][0][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								if ( zphase ) fftw_3D_in[eq][1][1][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								if ( zphase ) fftw_3D_in[eq][1][0][1] += sign* quart[order_div][x] / arg.def;
									order_div = order_mod;
								if ( zphase ) fftw_3D_in[eq][1][1][1] += sign* quart[order_div][x] / arg.def;
							}
	
							if ( zphase ) Count[eq] += 1;
						}
					}
				}

				qq = 0;

				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_3D( fftw_3D_in[i], ((double)Count[i]) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] )  qq += 1;

			}
			else /* Standard */ {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {

						n = fread( quart, sizeof( float ), 4*Param->X_final, in_fp );
						if ( n != 4*Param->X_final ) fprintf( stderr, "input error!\n" );

						for ( x = 0 ; x < Param->X_final ; x++ ) {

							int	eq = coord2( 0, z, y, x, Param );
							int	sign = +1;

							if ( !eq ) first_point+= sqrt( quart[0][x]*quart[0][x] +
										       quart[1][x]*quart[1][x] +
										       quart[2][x]*quart[2][x] +
										       quart[3][x]*quart[3][x] );
	
							if ( !zphase ) {
								if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
								if ( !Count[eq] ) setS_3D( fftw_3D_in[eq], 0.0 );
							}
							if ( !arg.swap_phases ) {
								fftw_3D_in[eq][zphase][0][0] += sign* quart[0][x] / arg.def;
								fftw_3D_in[eq][zphase][0][1] += sign* quart[1][x] / arg.def;
								fftw_3D_in[eq][zphase][1][0] += sign* quart[2][x] / arg.def;
								fftw_3D_in[eq][zphase][1][1] += sign* quart[3][x] / arg.def;
							}
							else if ( arg.swap_phases ) {
								exit( 2 );
								int	dividend = 10000000;
								int	order_div = arg.swap_phases;
								int	order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][zphase][0][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
									fftw_3D_in[eq][zphase][1][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][0][0][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][0][1][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][1][0][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][1][1][0] += sign* quart[order_div][x] / arg.def;
									dividend /= 10;
									order_div = order_mod; order_mod = order_div % dividend;
									order_div -= order_mod; order_div /= dividend;
								fftw_3D_in[eq][1][0][1] += sign* quart[order_div][x] / arg.def;
									order_div = order_mod;
								fftw_3D_in[eq][1][1][1] += sign* quart[order_div][x] / arg.def;
							}
	
							if ( zphase ) Count[eq] += 1;

						}
					}
				}

				qq = 0;

				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_3D( fftw_3D_in[i], ((double)Count[i]) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] )  qq += 1;

				*N_init = qq;


			}

			for ( z = Param->Z_final ; z < Param->twoZ_final ; z++ ) {
				for ( y = Param->Y_final ; y < Param->twoY_final ; y++ ) {
					for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_3D( fftw_3D_in[coord2( 0, z, y, x, Param )], 0.0 );
				}
			}

			for ( z = 0 ; z < Param->Z_final ; z++ ) 
				for ( y = 0 ; y < Param->Y_final ; y++ ) multS_3D( fftw_3D_in[coord2( 0, z, y, 0, Param )], arg.X_correct );
			for ( y = 0 ; y < Param->Y_final ; y++ ) 
				for ( x = 0 ; x < Param->X_final ; x++ ) multS_3D( fftw_3D_in[coord2( 0, 0, y, x, Param )], arg.Z_correct );
			for ( x = 0 ; x < Param->X_final ; x++ ) 
				for ( z = 0 ; z < Param->Z_final ; z++ ) multS_3D( fftw_3D_in[coord2( 0, z, 0, x, Param )], arg.Y_correct );

		}

	}

if ( arg.debug ) fprintf( stderr, "Exiting readPhfDirect!\n" );

}

