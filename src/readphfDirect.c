#include "util.h"
#include "args.h"
#include "readphfDirect.h"

void    readPhfDirect( FILE *in_fp, void* data_in, int *N_init, param_t* Param, arg_t arg, int coord_choice, sampling_t* Sampling)
{
        int     i, n;
        int     x, y, z, t;
        int     q;

	double	first_point = 0.0;

	static	int	*Count = NULL;
	if ( !Count ) Count = (int*) malloc( Param->ft_end * sizeof( int ) );

if ( arg.debug ) fprintf( stderr, "Enter readPhfDirect\n" );

	switch ( arg.dim ) {


		case 3: {

			int	zphase;
                        fftw_oct      *fftw_3D_in = (fftw_oct*) data_in;

                        float   oct[8][Param->X_init];
			int qq = 0;
			int nr = 0;
			int q_max = Sampling ? (*N_init+Sampling->reject.n)*Param->X_init : *N_init*Param->X_init ;

			if ( arg.start_zero ) for ( i = 0 ; i < Sampling->missing.n ; i++ )  setS_3D( fftw_3D_in[Sampling->missing.v[i]], 0.0 );
			for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

			if ( Sampling ) {
				for ( q = 0 ; q < q_max ; q+= Param->X_init ) {

if ( arg.debug )  fprintf( stderr, "q/q_max = %d/%d\n", q, q_max );

				n = fread( oct[0], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				n = fread( oct[1], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				n = fread( oct[2], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				n = fread( oct[3], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				n = fread( oct[4], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				n = fread( oct[5], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				n = fread( oct[6], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				n = fread( oct[7], sizeof( float ), Param->X_final, in_fp );
					if ( n != Param->X_final ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }

				for ( x = 0 ; x < Param->X_final ; x+= 1 ) {

					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q+x ) {
						 nr += 1;
					}
					else {
						int	sign = +1;
						int	eq = Sampling->obtained.v[q+x];


						if ( !eq ) first_point = sqrt( oct[0][x]*oct[0][x] + oct[4][x]*oct[4][x] +
									       oct[1][x]*oct[1][x] + oct[5][x]*oct[5][x] +
									       oct[2][x]*oct[2][x] + oct[6][x]*oct[6][x] +
									       oct[3][x]*oct[3][x] + oct[7][x]*oct[7][x] );
	
						if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
						if ( !Count[eq] ) setS_3D( fftw_3D_in[eq], 0.0 );

						if ( !arg.swap_phases ) {
							fftw_3D_in[eq][0][0][0] += sign* oct[0][x] / arg.def;
							fftw_3D_in[eq][0][0][1] += sign* oct[1][x] / arg.def;
							fftw_3D_in[eq][0][1][0] += sign* oct[2][x] / arg.def;
							fftw_3D_in[eq][0][1][1] += sign* oct[3][x] / arg.def;
							fftw_3D_in[eq][1][0][0] += sign* oct[4][x] / arg.def;
							fftw_3D_in[eq][1][0][1] += sign* oct[5][x] / arg.def;
							fftw_3D_in[eq][1][1][0] += sign* oct[6][x] / arg.def;
							fftw_3D_in[eq][1][1][1] += sign* oct[7][x] / arg.def;
						}
						else if ( arg.swap_phases ) {
							exit( 1 );
//								int	dividend = 10000000;
//								int	order_div = arg.swap_phases;
//								int	order_mod = order_div % dividend;
//									order_div -= order_mod; order_div /= dividend;
//								if ( !zphase ) fftw_3D_in[eq][0][0][0] += sign* quart[order_div][x] / arg.def;
//									dividend /= 10;
//									order_div = order_mod; order_mod = order_div % dividend;
//									order_div -= order_mod; order_div /= dividend;
//								if ( !zphase ) fftw_3D_in[eq][0][1][0] += sign* quart[order_div][x] / arg.def;
//									dividend /= 10;
//									order_div = order_mod; order_mod = order_div % dividend;
//									order_div -= order_mod; order_div /= dividend;
//								if ( !zphase ) fftw_3D_in[eq][0][0][0] += sign* quart[order_div][x] / arg.def;
//									dividend /= 10;
//									order_div = order_mod; order_mod = order_div % dividend;
//									order_div -= order_mod; order_div /= dividend;
//								if ( !zphase ) fftw_3D_in[eq][0][1][0] += sign* quart[order_div][x] / arg.def;
//									dividend /= 10;
//									order_div = order_mod; order_mod = order_div % dividend;
//									order_div -= order_mod; order_div /= dividend;
//								if ( zphase ) fftw_3D_in[eq][1][0][0] += sign* quart[order_div][x] / arg.def;
//									dividend /= 10;
//									order_div = order_mod; order_mod = order_div % dividend;
//									order_div -= order_mod; order_div /= dividend;
//								if ( zphase ) fftw_3D_in[eq][1][1][0] += sign* quart[order_div][x] / arg.def;
//									dividend /= 10;
//									order_div = order_mod; order_mod = order_div % dividend;
//									order_div -= order_mod; order_div /= dividend;
//								if ( zphase ) fftw_3D_in[eq][1][0][1] += sign* quart[order_div][x] / arg.def;
//									order_div = order_mod;
//								if ( zphase ) fftw_3D_in[eq][1][1][1] += sign* quart[order_div][x] / arg.def;
							}
	
							Count[eq] += 1;
						}
					}
				}

				qq = 0;

				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_3D( fftw_3D_in[i], ((double)Count[i]) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] )  qq += 1;

				*N_init = qq;

			}
			else /* Standard */ {
                        	float   quart[4][Param->X_final];
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {

						n = fread( quart, sizeof( float ), 4*Param->X_final, in_fp );
						if ( n != 4*Param->X_final ) fprintf( stderr, "input error!\n" );

						for ( x = 0 ; x < Param->X_final ; x++ ) {

							int	eq = coord_choice == 1 ? coord1( 0, z, y, x, Param ) : coord2( 0, z, y, x, Param );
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
					for ( x = 0 ; x < Param->twoX_final ; x++ ) {
						int	c = coord_choice == 1 ? coord1( 0, z, y, x, Param ) : coord2( 0, z, y, x, Param );
						setS_3D( fftw_3D_in[c], 0.0 );
					}
				}
			}

			for ( z = 0 ; z < Param->Z_final ; z++ ) for ( y = 0 ; y < Param->Y_final ; y++ ) {
					int	c = coord_choice == 1 ? coord1( 0, z, y, 0, Param ) : coord2( 0, z, y, 0, Param );
					multS_3D( fftw_3D_in[c], arg.X_correct );
			}
			for ( y = 0 ; y < Param->Y_final ; y++ ) for ( x = 0 ; x < Param->X_final ; x++ ) {
					int	c = coord_choice == 1 ? coord1( 0, 0, y, x, Param ) : coord2( 0, 0, y, x, Param );
					multS_3D( fftw_3D_in[c], arg.Z_correct );
			}
			for ( x = 0 ; x < Param->X_final ; x++ ) for ( z = 0 ; z < Param->Z_final ; z++ ) {
					int	c = coord_choice == 1 ? coord1( 0, z, 0, x, Param ) : coord2( 0, z, 0, x, Param );
					multS_3D( fftw_3D_in[c], arg.Y_correct );
			}

		} break;

		case 4: {

                        fftw_hex      *fftw_4D_in = (fftw_hex*) data_in;

			float	hex16[16*Param->X_init]; 
                        float   *hex[16];
			int qq = 0;
			int nr = 0;
			int q_max = Sampling ? (*N_init+Sampling->reject.n) : *N_init ;

			if ( arg.start_zero ) for ( i = 0 ; i < Sampling->missing.n ; i++ )  setS_4D( fftw_4D_in[Sampling->missing.v[i]], 0.0 );
			for ( i = 0 ; i < Param->ft_end ; i++ ) Count[i] = 0;

			if ( Sampling ) {
				for ( q = 0 ; q < q_max ; q+= Param->X_init ) {

if ( arg.debug )  if ( q % (128*Param->X_init) == 0 ) fprintf( stderr, "q/q_max = %d/%d\n", q, q_max );

				n = fread( hex16, sizeof( float ), 16*Param->X_init, in_fp );
					if ( n != 16*Param->X_init ) { fprintf( stderr, "input error!\n" ); exit( 1 ); }
				hex[0] = &hex16[0*Param->X_init];  hex[8] = &hex16[8*Param->X_init];
				hex[1] = &hex16[1*Param->X_init];  hex[9] = &hex16[9*Param->X_init];
				hex[2] = &hex16[2*Param->X_init];  hex[10] = &hex16[10*Param->X_init];
				hex[3] = &hex16[3*Param->X_init];  hex[11] = &hex16[11*Param->X_init];
				hex[4] = &hex16[4*Param->X_init];  hex[12] = &hex16[12*Param->X_init];
				hex[5] = &hex16[5*Param->X_init];  hex[13] = &hex16[13*Param->X_init];
				hex[6] = &hex16[6*Param->X_init];  hex[14] = &hex16[14*Param->X_init];
				hex[7] = &hex16[7*Param->X_init];  hex[15] = &hex16[15*Param->X_init];

				for ( x = 0 ; x < Param->X_init ; x+= 1 ) {

					if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q+x ) {
						 nr += 1;
					}
					else {
						int	sign = +1;
						int	eq = Sampling->obtained.v[q+x];


						if ( !eq ) first_point = sqrt( hex[0][x]*hex[0][x] + hex[8][x]*hex[8][x] +
									       hex[1][x]*hex[1][x] + hex[9][x]*hex[9][x] +
									       hex[2][x]*hex[2][x] + hex[10][x]*hex[10][x] +
									       hex[3][x]*hex[3][x] + hex[11][x]*hex[11][x] +
									       hex[4][x]*hex[4][x] + hex[12][x]*hex[12][x] +
									       hex[5][x]*hex[5][x] + hex[13][x]*hex[13][x] +
									       hex[6][x]*hex[6][x] + hex[14][x]*hex[14][x] +
									       hex[7][x]*hex[7][x] + hex[15][x]*hex[15][x] );
	
						if (arg.alt_neg && !Sampling->odd_even.v[q]) sign = -1;
						if ( !Count[eq] ) setS_4D( fftw_4D_in[eq], 0.0 );

						if ( !arg.swap_phases ) {
							fftw_4D_in[eq][0][0][0][0] += sign* hex[0][x] / arg.def;
							fftw_4D_in[eq][0][0][0][1] += sign* hex[1][x] / arg.def;
							fftw_4D_in[eq][0][0][1][0] += sign* hex[2][x] / arg.def;
							fftw_4D_in[eq][0][0][1][1] += sign* hex[3][x] / arg.def;
							fftw_4D_in[eq][0][1][0][0] += sign* hex[4][x] / arg.def;
							fftw_4D_in[eq][0][1][0][1] += sign* hex[5][x] / arg.def;
							fftw_4D_in[eq][0][1][1][0] += sign* hex[6][x] / arg.def;
							fftw_4D_in[eq][0][1][1][1] += sign* hex[7][x] / arg.def;
							fftw_4D_in[eq][1][0][0][0] += sign* hex[8][x] / arg.def;
							fftw_4D_in[eq][1][0][0][1] += sign* hex[9][x] / arg.def;
							fftw_4D_in[eq][1][0][1][0] += sign* hex[10][x] / arg.def;
							fftw_4D_in[eq][1][0][1][1] += sign* hex[11][x] / arg.def;
							fftw_4D_in[eq][1][1][0][0] += sign* hex[12][x] / arg.def;
							fftw_4D_in[eq][1][1][0][1] += sign* hex[13][x] / arg.def;
							fftw_4D_in[eq][1][1][1][0] += sign* hex[14][x] / arg.def;
							fftw_4D_in[eq][1][1][1][1] += sign* hex[15][x] / arg.def;
						}
						else if ( arg.swap_phases ) {
							int	dividend = 10000000;
							int	order_div = arg.swap_phases;
							int	order_mod = order_div % dividend;
								order_div -= order_mod; order_div /= dividend;
						}

						Count[eq] += 1;
					}
				}

				qq = 0;

				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] && arg.NUA == 0 ) divS_4D( fftw_4D_in[i], ((double)Count[i]) );
				for ( i = 0 ; i < Param->ft_end ; i++ ) if ( Count[i] )  qq += 1;

				*N_init = qq;

				}
			}
			else /* Standard */ {
if ( arg.debug ) fprintf( stderr, "Entering case 4, Standard\n");
				exit ( 1 ) ;

			}

//			for ( t = Param->T_final ; t < Param->twoT_final ; t++ ) {
//			for ( z = Param->Z_final ; z < Param->twoZ_final ; z++ ) {
//				for ( y = Param->Y_final ; y < Param->twoY_final ; y++ ) {
//					for ( x = 0 ; x < Param->twoX_final ; x++ ) setS_4D( fftw_4D_in[coord2( t, z, y, x, Param )], 0.0 );
//				}
//			}
//			}
//
//			for ( z = 0 ; z < Param->Z_final ; z++ ) 
//				for ( y = 0 ; y < Param->Y_final ; y++ ) multS_4D( fftw_4D_in[coord2( t, z, y, 0, Param )], arg.X_correct );
//			for ( y = 0 ; y < Param->Y_final ; y++ ) 
//				for ( x = 0 ; x < Param->X_final ; x++ ) multS_4D( fftw_4D_in[coord2( t, 0, y, x, Param )], arg.Z_correct );
//			for ( x = 0 ; x < Param->X_final ; x++ ) 
//				for ( z = 0 ; z < Param->Z_final ; z++ ) multS_4D( fftw_4D_in[coord2( t, z, 0, x, Param )], arg.Y_correct );
//

		} break;

		default : {
			if ( arg.debug ) fprintf( stderr, "Entering default\n");
			exit( 1 );
		}
			
	}

	if ( arg.debug ) fprintf( stderr, "Exiting readPhfDirect!\n" );

}

