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

		} break;

