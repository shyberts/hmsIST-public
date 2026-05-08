#include "util.h"

#include "args.h"

void	writePhf( FILE *out_fp, void* data_out, param_t* Param, arg_t arg, int coord_choice, sampling_t* Sampling)
{
	int	i, n;
	int	x, y, z, t, u;
	int	q, nr = 0;

fprintf( stderr, "writePhf #1\n" );
	switch ( arg.dim ) {
		case 1: {
			fftw_complex	*fftw_out = (fftw_complex*) data_out;

			static	float	*stream_r = NULL;
			static	float	*stream_i = NULL;;
			if ( !stream_r ) stream_r = (float*) malloc( Param->X_final * sizeof(float) );
			if ( !stream_i ) stream_i = (float*) malloc( Param->X_final * sizeof(float) );

			if ( Sampling ) {
				i = 0;
fprintf( stderr, "writePhf #2\n" );
                                for ( q = 0 ; q <Sampling->obtained.n ; q++ ) {
                                        int     eq = Sampling->obtained.v[q];
                                        if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
                                                nr += 1;
                                        }
                                        else {
						stream_r[i] = arg.def * fftw_out[eq][0];
						stream_i[i] = arg.def * fftw_out[eq][1];

						i += 1;
                                        }
				}
fprintf( stderr, "writePhf #3\n" );

				n = fwrite( stream_r, sizeof( float ), (Sampling->obtained.n-Sampling->reject.n), out_fp );
				if ( n != (Sampling->obtained.n-Sampling->reject.n) ) fprintf( stderr, "output error!\n" );
				n = fwrite( stream_i, sizeof( float ), (Sampling->obtained.n-Sampling->reject.n), out_fp );
				if ( n != (Sampling->obtained.n-Sampling->reject.n) ) fprintf( stderr, "output error!\n" );
fprintf( stderr, "writePhf #4\n" );

			}
			else {
			
				for ( i = 0 ; i < Param->X_final ; i++ ) {
					stream_r[i] = arg.def * fftw_out[i][0];
					stream_i[i] = arg.def * fftw_out[i][1];
				}

				stream_r[0] /= arg.X_correct;
				stream_i[0] /= arg.X_correct;

				n = fwrite( stream_r, sizeof( float ), Param->X_final, out_fp );
				if ( n != Param->X_final ) fprintf( stderr, "output error!\n" );
				n = fwrite( stream_i, sizeof( float ), Param->X_final, out_fp );
				if ( n != Param->X_final ) fprintf( stderr, "output error!\n" );

			}

		} break;
		case 2:	{
			fftw_quart	*fftw_2D_out = (fftw_quart*) data_out;

			float	quart[4];

			for ( y = 0 ; y < Param->Y_final ; y++ ) {
				int 	c = coord2( 0, 0, y, 0, Param );
				fftw_2D_out[c][0][0] /= arg.X_correct;
				fftw_2D_out[c][0][1] /= arg.X_correct;
				fftw_2D_out[c][1][0] /= arg.X_correct;
				fftw_2D_out[c][1][1] /= arg.X_correct;
			}

			for ( x = 0 ; x < Param->X_final ; x++ ) {
				int 	c = coord2( 0, 0, 0, x, Param );
				fftw_2D_out[c][0][0] /= arg.Y_correct;
				fftw_2D_out[c][0][1] /= arg.Y_correct;
				fftw_2D_out[c][1][0] /= arg.Y_correct;
				fftw_2D_out[c][1][1] /= arg.Y_correct;
			}

			if ( Sampling ) {
                                for ( q = 0 ; q <Sampling->obtained.n ; q++ ) {
                                        int     eq = Sampling->obtained.v[q];
                                        float   quart[4];
                                        if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
                                                nr += 1;
                                        }
                                        else {
                                                quart[0] = arg.def * fftw_2D_out[eq][0][0];
                                                quart[1] = arg.def * fftw_2D_out[eq][0][1];
                                                quart[2] = arg.def * fftw_2D_out[eq][1][0];
                                                quart[3] = arg.def * fftw_2D_out[eq][1][1];

                                                n = fwrite( quart, sizeof( float ), 4, out_fp );
						if ( n != 4 ) fprintf( stderr, "output error!\n" );
                                        }
                                }
			}
			else /* Standard */ {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int c = coord2( 0, 0, y, x, Param );

						quart[0] = arg.def * fftw_2D_out[c][0][0];
						quart[1] = arg.def * fftw_2D_out[c][0][1];
						quart[2] = arg.def * fftw_2D_out[c][1][0];
						quart[3] = arg.def * fftw_2D_out[c][1][1];

						n = fwrite( quart, sizeof( float ), 4, out_fp );
						if ( n != 4 ) fprintf( stderr, "output error!\n" );
					}
				}
			}

		} break;

		case 3: {
			fftw_oct	*fftw_3D_out = (fftw_oct*) data_out;

			float	oct[8];
#if(0)

			for ( y = 0 ; y < Param->Y_final ; y++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					int 	c = coord2( 0, z, y, 0, Param );
					fftw_3D_out[c][0][0][0] /= arg.X_correct;
					fftw_3D_out[c][0][0][1] /= arg.X_correct;
					fftw_3D_out[c][0][1][0] /= arg.X_correct;
					fftw_3D_out[c][0][1][1] /= arg.X_correct;
					fftw_3D_out[c][1][0][0] /= arg.X_correct;
					fftw_3D_out[c][1][0][1] /= arg.X_correct;
					fftw_3D_out[c][1][1][0] /= arg.X_correct;
					fftw_3D_out[c][1][1][1] /= arg.X_correct;
				}
			}

			for ( x = 0 ; x < Param->X_final ; x++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					int 	c = coord2( 0, z, 0, x, Param );
					fftw_3D_out[c][0][0][0] /= arg.Y_correct;
					fftw_3D_out[c][0][0][1] /= arg.Y_correct;
					fftw_3D_out[c][0][1][0] /= arg.Y_correct;
					fftw_3D_out[c][0][1][1] /= arg.Y_correct;
					fftw_3D_out[c][1][0][0] /= arg.Y_correct;
					fftw_3D_out[c][1][0][1] /= arg.Y_correct;
					fftw_3D_out[c][1][1][0] /= arg.Y_correct;
					fftw_3D_out[c][1][1][1] /= arg.Y_correct;
				}
			}

			for ( x = 0 ; x < Param->X_final ; x++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					int 	c = coord2( 0, 0, y, x, Param );
					fftw_3D_out[c][0][0][0] /= arg.Z_correct;
					fftw_3D_out[c][0][0][1] /= arg.Z_correct;
					fftw_3D_out[c][0][1][0] /= arg.Z_correct;
					fftw_3D_out[c][0][1][1] /= arg.Z_correct;
					fftw_3D_out[c][1][0][0] /= arg.Z_correct;
					fftw_3D_out[c][1][0][1] /= arg.Z_correct;
					fftw_3D_out[c][1][1][0] /= arg.Z_correct;
					fftw_3D_out[c][1][1][1] /= arg.Z_correct;
				}
			}
#endif

                        if ( Sampling ) {
			       for ( q = 0 ; q <Sampling->obtained.n ; q++ ) {
                                        int     eq = Sampling->obtained.v[q];
                                        if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
                                                nr += 1;
                                        }
                                        else {
                                                oct[0] =  arg.def * fftw_3D_out[eq][0][0][0];
                                                oct[1] =  arg.def * fftw_3D_out[eq][0][0][1];
                                                oct[2] =  arg.def * fftw_3D_out[eq][0][1][0];
                                                oct[3] =  arg.def * fftw_3D_out[eq][0][1][1];
                                                oct[4] =  arg.def * fftw_3D_out[eq][1][0][0];
                                                oct[5] =  arg.def * fftw_3D_out[eq][1][0][1];
                                                oct[6] =  arg.def * fftw_3D_out[eq][1][1][0];
                                                oct[7] =  arg.def * fftw_3D_out[eq][1][1][1];

                                                n = fwrite( oct, sizeof( float ), 8, out_fp );
                                                if ( n != 8 ) fprintf( stderr, "output error!\n" );
                               		}
                        	}
			}
			else /* Standard */ {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						for ( x = 0 ; x < Param->X_final ; x++ ) {
							int c = coord2( 0, z, y, x, Param );

							oct[0] = arg.def * fftw_3D_out[c][0][0][0];
							oct[1] = arg.def * fftw_3D_out[c][0][0][1];
							oct[2] = arg.def * fftw_3D_out[c][0][1][0];
							oct[3] = arg.def * fftw_3D_out[c][0][1][1];
							oct[4] = arg.def * fftw_3D_out[c][1][0][0];
							oct[5] = arg.def * fftw_3D_out[c][1][0][1];
							oct[6] = arg.def * fftw_3D_out[c][1][1][0];
							oct[7] = arg.def * fftw_3D_out[c][1][1][1];
	
							n = fwrite( oct, sizeof( float ), 8, out_fp );
							if ( n != 8 ) fprintf( stderr, "output error!\n" );
					
						}
					}
				}
			}

		} break;

		case 4: {
			fftw_hex	*fftw_4D_out = (fftw_hex*) data_out;

			float	hex[16];
			
			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int 	c = coord2( t, z, y, 0, Param );
						fftw_4D_out[c][0][0][0][0] /= arg.X_correct; fftw_4D_out[c][0][0][0][1] /= arg.X_correct;
						fftw_4D_out[c][0][0][1][0] /= arg.X_correct; fftw_4D_out[c][0][0][1][1] /= arg.X_correct;
						fftw_4D_out[c][0][1][0][0] /= arg.X_correct; fftw_4D_out[c][0][1][0][1] /= arg.X_correct;
						fftw_4D_out[c][0][1][1][0] /= arg.X_correct; fftw_4D_out[c][0][1][1][1] /= arg.X_correct;
						fftw_4D_out[c][1][0][0][0] /= arg.X_correct; fftw_4D_out[c][1][0][0][1] /= arg.X_correct;
						fftw_4D_out[c][1][0][1][0] /= arg.X_correct; fftw_4D_out[c][1][0][1][1] /= arg.X_correct;
						fftw_4D_out[c][1][1][0][0] /= arg.X_correct; fftw_4D_out[c][1][1][0][1] /= arg.X_correct;
						fftw_4D_out[c][1][1][1][0] /= arg.X_correct; fftw_4D_out[c][1][1][1][1] /= arg.X_correct;
					}
				}
			}

			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int 	c = coord2( t, z, 0, x, Param );
						fftw_4D_out[c][0][0][0][0] /= arg.Y_correct; fftw_4D_out[c][0][0][0][1] /= arg.Y_correct;
						fftw_4D_out[c][0][0][1][0] /= arg.Y_correct; fftw_4D_out[c][0][0][1][1] /= arg.Y_correct;
						fftw_4D_out[c][0][1][0][0] /= arg.Y_correct; fftw_4D_out[c][0][1][0][1] /= arg.Y_correct;
						fftw_4D_out[c][0][1][1][0] /= arg.Y_correct; fftw_4D_out[c][0][1][1][1] /= arg.Y_correct;
						fftw_4D_out[c][1][0][0][0] /= arg.Y_correct; fftw_4D_out[c][1][0][0][1] /= arg.Y_correct;
						fftw_4D_out[c][1][0][1][0] /= arg.Y_correct; fftw_4D_out[c][1][0][1][1] /= arg.Y_correct;
						fftw_4D_out[c][1][1][0][0] /= arg.Y_correct; fftw_4D_out[c][1][1][0][1] /= arg.Y_correct;
						fftw_4D_out[c][1][1][1][0] /= arg.Y_correct; fftw_4D_out[c][1][1][1][1] /= arg.Y_correct;
					}
				}
			}

			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int 	c = coord2( t, 0, y, x, Param );
						fftw_4D_out[c][0][0][0][0] /= arg.Z_correct; fftw_4D_out[c][0][0][0][1] /= arg.Z_correct;
						fftw_4D_out[c][0][0][1][0] /= arg.Z_correct; fftw_4D_out[c][0][0][1][1] /= arg.Z_correct;
						fftw_4D_out[c][0][1][0][0] /= arg.Z_correct; fftw_4D_out[c][0][1][0][1] /= arg.Z_correct;
						fftw_4D_out[c][0][1][1][0] /= arg.Z_correct; fftw_4D_out[c][0][1][1][1] /= arg.Z_correct;
						fftw_4D_out[c][1][0][0][0] /= arg.Z_correct; fftw_4D_out[c][1][0][0][1] /= arg.Z_correct;
						fftw_4D_out[c][1][0][1][0] /= arg.Z_correct; fftw_4D_out[c][1][0][1][1] /= arg.Z_correct;
						fftw_4D_out[c][1][1][0][0] /= arg.Z_correct; fftw_4D_out[c][1][1][0][1] /= arg.Z_correct;
						fftw_4D_out[c][1][1][1][0] /= arg.Z_correct; fftw_4D_out[c][1][1][1][1] /= arg.Z_correct;
					}
				}
			}

			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int 	c = coord2( 0, z, y, x, Param );
						fftw_4D_out[c][0][0][0][0] /= arg.T_correct; fftw_4D_out[c][0][0][0][1] /= arg.T_correct;
						fftw_4D_out[c][0][0][1][0] /= arg.T_correct; fftw_4D_out[c][0][0][1][1] /= arg.T_correct;
						fftw_4D_out[c][0][1][0][0] /= arg.T_correct; fftw_4D_out[c][0][1][0][1] /= arg.T_correct;
						fftw_4D_out[c][0][1][1][0] /= arg.T_correct; fftw_4D_out[c][0][1][1][1] /= arg.T_correct;
						fftw_4D_out[c][1][0][0][0] /= arg.T_correct; fftw_4D_out[c][1][0][0][1] /= arg.T_correct;
						fftw_4D_out[c][1][0][1][0] /= arg.T_correct; fftw_4D_out[c][1][0][1][1] /= arg.T_correct;
						fftw_4D_out[c][1][1][0][0] /= arg.T_correct; fftw_4D_out[c][1][1][0][1] /= arg.T_correct;
						fftw_4D_out[c][1][1][1][0] /= arg.T_correct; fftw_4D_out[c][1][1][1][1] /= arg.T_correct;
						}
				}
			}


                        if ( Sampling ) {
			       for ( q = 0 ; q <Sampling->obtained.n ; q++ ) {
                                        int     eq = Sampling->obtained.v[q];
                                        if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
                                                nr += 1;
                                        }
                                        else {
						hex[0] = arg.def * fftw_4D_out[eq][0][0][0][0];
						hex[1] = arg.def * fftw_4D_out[eq][0][0][0][1];
						hex[2] = arg.def * fftw_4D_out[eq][0][0][1][0];
						hex[3] = arg.def * fftw_4D_out[eq][0][0][1][1];
						hex[4] = arg.def * fftw_4D_out[eq][0][1][0][0];
						hex[5] = arg.def * fftw_4D_out[eq][0][1][0][1];
						hex[6] = arg.def * fftw_4D_out[eq][0][1][1][0];
						hex[7] = arg.def * fftw_4D_out[eq][0][1][1][1];
						hex[8] = arg.def * fftw_4D_out[eq][1][0][0][0];
						hex[9] = arg.def * fftw_4D_out[eq][1][0][0][1];
						hex[10] = arg.def * fftw_4D_out[eq][1][0][1][0];
						hex[11] = arg.def * fftw_4D_out[eq][1][0][1][1];
						hex[12] = arg.def * fftw_4D_out[eq][1][1][0][0];
						hex[13] = arg.def * fftw_4D_out[eq][1][1][0][1];
						hex[14] = arg.def * fftw_4D_out[eq][1][1][1][0];
						hex[15] = arg.def * fftw_4D_out[eq][1][1][1][1];

                                                n = fwrite( hex, sizeof( float ), 16, out_fp );
                                                if ( n != 16 ) fprintf( stderr, "output error!\n" );
                               		}
                        	}
			}
			else /* Standard */ {
				for ( t = 0 ; t < Param->T_final ; t++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						for ( y = 0 ; y < Param->Y_final ; y++ ) {
							for ( x = 0 ; x < Param->X_final ; x++ ) {
								int c = coord2( t, z, y, x, Param );

								hex[0] = arg.def * fftw_4D_out[c][0][0][0][0];
								hex[1] = arg.def * fftw_4D_out[c][0][0][0][1];
								hex[2] = arg.def * fftw_4D_out[c][0][0][1][0];
								hex[3] = arg.def * fftw_4D_out[c][0][0][1][1];
								hex[4] = arg.def * fftw_4D_out[c][0][1][0][0];
								hex[5] = arg.def * fftw_4D_out[c][0][1][0][1];
								hex[6] = arg.def * fftw_4D_out[c][0][1][1][0];
								hex[7] = arg.def * fftw_4D_out[c][0][1][1][1];
								hex[8] = arg.def * fftw_4D_out[c][1][0][0][0];
								hex[9] = arg.def * fftw_4D_out[c][1][0][0][1];
								hex[10] = arg.def * fftw_4D_out[c][1][0][1][0];
								hex[11] = arg.def * fftw_4D_out[c][1][0][1][1];
								hex[12] = arg.def * fftw_4D_out[c][1][1][0][0];
								hex[13] = arg.def * fftw_4D_out[c][1][1][0][1];
								hex[14] = arg.def * fftw_4D_out[c][1][1][1][0];
								hex[15] = arg.def * fftw_4D_out[c][1][1][1][1];

								n = fwrite( hex, sizeof( float ), 16, out_fp );
								if ( n != 16 ) fprintf( stderr, "output error!\n" );
							}
						}
					}
				}
			}

		} break;

#if(0)
		case 5: {
			fftw_b32	*fftw_5D_out = (fftw_b32*) data_out;

			float	b32[32];
			
		for ( u = 0 ; u < Param->U_final ; u++ ) {
			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( y = 0 ; y < Param->Y_final ; y++ ) {
						int 	c = coord2_32( u, t, z, y, 0, Param );
						fftw_5D_out[c][0][0][0][0][0] /= arg.X_correct; fftw_5D_out[c][0][0][0][0][1] /= arg.X_correct;
						fftw_5D_out[c][0][0][0][1][0] /= arg.X_correct; fftw_5D_out[c][0][0][0][1][1] /= arg.X_correct;
						fftw_5D_out[c][0][0][1][0][0] /= arg.X_correct; fftw_5D_out[c][0][0][1][0][1] /= arg.X_correct;
						fftw_5D_out[c][0][0][1][1][0] /= arg.X_correct; fftw_5D_out[c][0][0][1][1][1] /= arg.X_correct;
						fftw_5D_out[c][0][1][0][0][0] /= arg.X_correct; fftw_5D_out[c][0][1][0][0][1] /= arg.X_correct;
						fftw_5D_out[c][0][1][0][1][0] /= arg.X_correct; fftw_5D_out[c][0][1][0][1][1] /= arg.X_correct;
						fftw_5D_out[c][0][1][1][0][0] /= arg.X_correct; fftw_5D_out[c][0][1][1][0][1] /= arg.X_correct;
						fftw_5D_out[c][0][1][1][1][0] /= arg.X_correct; fftw_5D_out[c][0][1][1][1][1] /= arg.X_correct;
						fftw_5D_out[c][1][0][0][0][0] /= arg.X_correct; fftw_5D_out[c][1][0][0][0][1] /= arg.X_correct;
						fftw_5D_out[c][1][0][0][1][0] /= arg.X_correct; fftw_5D_out[c][1][0][0][1][1] /= arg.X_correct;
						fftw_5D_out[c][1][0][1][0][0] /= arg.X_correct; fftw_5D_out[c][1][0][1][0][1] /= arg.X_correct;
						fftw_5D_out[c][1][0][1][1][0] /= arg.X_correct; fftw_5D_out[c][1][0][1][1][1] /= arg.X_correct;
						fftw_5D_out[c][1][1][0][0][0] /= arg.X_correct; fftw_5D_out[c][1][1][0][0][1] /= arg.X_correct;
						fftw_5D_out[c][1][1][0][1][0] /= arg.X_correct; fftw_5D_out[c][1][1][0][1][1] /= arg.X_correct;
						fftw_5D_out[c][1][1][1][0][0] /= arg.X_correct; fftw_5D_out[c][1][1][1][0][1] /= arg.X_correct;
						fftw_5D_out[c][1][1][1][1][0] /= arg.X_correct; fftw_5D_out[c][1][1][1][1][1] /= arg.X_correct;
					}
				}
			}
		}

			
		for ( u = 0 ; u < Param->U_final ; u++ ) {
			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( z = 0 ; z < Param->Z_final ; z++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int 	c = coord2_32( u, t, z, 0, x, Param );
						fftw_5D_out[c][0][0][0][0][0] /= arg.Y_correct; fftw_5D_out[c][0][0][0][0][1] /= arg.Y_correct;
						fftw_5D_out[c][0][0][0][1][0] /= arg.Y_correct; fftw_5D_out[c][0][0][0][1][1] /= arg.Y_correct;
						fftw_5D_out[c][0][0][1][0][0] /= arg.Y_correct; fftw_5D_out[c][0][0][1][0][1] /= arg.Y_correct;
						fftw_5D_out[c][0][0][1][1][0] /= arg.Y_correct; fftw_5D_out[c][0][0][1][1][1] /= arg.Y_correct;
						fftw_5D_out[c][0][1][0][0][0] /= arg.Y_correct; fftw_5D_out[c][0][1][0][0][1] /= arg.Y_correct;
						fftw_5D_out[c][0][1][0][1][0] /= arg.Y_correct; fftw_5D_out[c][0][1][0][1][1] /= arg.Y_correct;
						fftw_5D_out[c][0][1][1][0][0] /= arg.Y_correct; fftw_5D_out[c][0][1][1][0][1] /= arg.Y_correct;
						fftw_5D_out[c][0][1][1][1][0] /= arg.Y_correct; fftw_5D_out[c][0][1][1][1][1] /= arg.Y_correct;
						fftw_5D_out[c][1][0][0][0][0] /= arg.Y_correct; fftw_5D_out[c][1][0][0][0][1] /= arg.Y_correct;
						fftw_5D_out[c][1][0][0][1][0] /= arg.Y_correct; fftw_5D_out[c][1][0][0][1][1] /= arg.Y_correct;
						fftw_5D_out[c][1][0][1][0][0] /= arg.Y_correct; fftw_5D_out[c][1][0][1][0][1] /= arg.Y_correct;
						fftw_5D_out[c][1][0][1][1][0] /= arg.Y_correct; fftw_5D_out[c][1][0][1][1][1] /= arg.Y_correct;
						fftw_5D_out[c][1][1][0][0][0] /= arg.Y_correct; fftw_5D_out[c][1][1][0][0][1] /= arg.Y_correct;
						fftw_5D_out[c][1][1][0][1][0] /= arg.Y_correct; fftw_5D_out[c][1][1][0][1][1] /= arg.Y_correct;
						fftw_5D_out[c][1][1][1][0][0] /= arg.Y_correct; fftw_5D_out[c][1][1][1][0][1] /= arg.Y_correct;
						fftw_5D_out[c][1][1][1][1][0] /= arg.Y_correct; fftw_5D_out[c][1][1][1][1][1] /= arg.Y_correct;
					}
				}
			}
		}
			
		for ( u = 0 ; u < Param->U_final ; u++ ) {
			for ( t = 0 ; t < Param->T_final ; t++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int 	c = coord2_32( u, t, 0, y, x, Param );
						fftw_5D_out[c][0][0][0][0][0] /= arg.Z_correct; fftw_5D_out[c][0][0][0][0][1] /= arg.Z_correct;
						fftw_5D_out[c][0][0][0][1][0] /= arg.Z_correct; fftw_5D_out[c][0][0][0][1][1] /= arg.Z_correct;
						fftw_5D_out[c][0][0][1][0][0] /= arg.Z_correct; fftw_5D_out[c][0][0][1][0][1] /= arg.Z_correct;
						fftw_5D_out[c][0][0][1][1][0] /= arg.Z_correct; fftw_5D_out[c][0][0][1][1][1] /= arg.Z_correct;
						fftw_5D_out[c][0][1][0][0][0] /= arg.Z_correct; fftw_5D_out[c][0][1][0][0][1] /= arg.Z_correct;
						fftw_5D_out[c][0][1][0][1][0] /= arg.Z_correct; fftw_5D_out[c][0][1][0][1][1] /= arg.Z_correct;
						fftw_5D_out[c][0][1][1][0][0] /= arg.Z_correct; fftw_5D_out[c][0][1][1][0][1] /= arg.Z_correct;
						fftw_5D_out[c][0][1][1][1][0] /= arg.Z_correct; fftw_5D_out[c][0][1][1][1][1] /= arg.Z_correct;
						fftw_5D_out[c][1][0][0][0][0] /= arg.Z_correct; fftw_5D_out[c][1][0][0][0][1] /= arg.Z_correct;
						fftw_5D_out[c][1][0][0][1][0] /= arg.Z_correct; fftw_5D_out[c][1][0][0][1][1] /= arg.Z_correct;
						fftw_5D_out[c][1][0][1][0][0] /= arg.Z_correct; fftw_5D_out[c][1][0][1][0][1] /= arg.Z_correct;
						fftw_5D_out[c][1][0][1][1][0] /= arg.Z_correct; fftw_5D_out[c][1][0][1][1][1] /= arg.Z_correct;
						fftw_5D_out[c][1][1][0][0][0] /= arg.Z_correct; fftw_5D_out[c][1][1][0][0][1] /= arg.Z_correct;
						fftw_5D_out[c][1][1][0][1][0] /= arg.Z_correct; fftw_5D_out[c][1][1][0][1][1] /= arg.Z_correct;
						fftw_5D_out[c][1][1][1][0][0] /= arg.Z_correct; fftw_5D_out[c][1][1][1][0][1] /= arg.Z_correct;
						fftw_5D_out[c][1][1][1][1][0] /= arg.Z_correct; fftw_5D_out[c][1][1][1][1][1] /= arg.Z_correct;
					}
				}
			}
		}
			
		for ( u = 0 ; u < Param->U_final ; u++ ) {
			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int 	c = coord2_32( u, 0, z, y, x, Param );
						fftw_5D_out[c][0][0][0][0][0] /= arg.T_correct; fftw_5D_out[c][0][0][0][0][1] /= arg.T_correct;
						fftw_5D_out[c][0][0][0][1][0] /= arg.T_correct; fftw_5D_out[c][0][0][0][1][1] /= arg.T_correct;
						fftw_5D_out[c][0][0][1][0][0] /= arg.T_correct; fftw_5D_out[c][0][0][1][0][1] /= arg.T_correct;
						fftw_5D_out[c][0][0][1][1][0] /= arg.T_correct; fftw_5D_out[c][0][0][1][1][1] /= arg.T_correct;
						fftw_5D_out[c][0][1][0][0][0] /= arg.T_correct; fftw_5D_out[c][0][1][0][0][1] /= arg.T_correct;
						fftw_5D_out[c][0][1][0][1][0] /= arg.T_correct; fftw_5D_out[c][0][1][0][1][1] /= arg.T_correct;
						fftw_5D_out[c][0][1][1][0][0] /= arg.T_correct; fftw_5D_out[c][0][1][1][0][1] /= arg.T_correct;
						fftw_5D_out[c][0][1][1][1][0] /= arg.T_correct; fftw_5D_out[c][0][1][1][1][1] /= arg.T_correct;
						fftw_5D_out[c][1][0][0][0][0] /= arg.T_correct; fftw_5D_out[c][1][0][0][0][1] /= arg.T_correct;
						fftw_5D_out[c][1][0][0][1][0] /= arg.T_correct; fftw_5D_out[c][1][0][0][1][1] /= arg.T_correct;
						fftw_5D_out[c][1][0][1][0][0] /= arg.T_correct; fftw_5D_out[c][1][0][1][0][1] /= arg.T_correct;
						fftw_5D_out[c][1][0][1][1][0] /= arg.T_correct; fftw_5D_out[c][1][0][1][1][1] /= arg.T_correct;
						fftw_5D_out[c][1][1][0][0][0] /= arg.T_correct; fftw_5D_out[c][1][1][0][0][1] /= arg.T_correct;
						fftw_5D_out[c][1][1][0][1][0] /= arg.T_correct; fftw_5D_out[c][1][1][0][1][1] /= arg.T_correct;
						fftw_5D_out[c][1][1][1][0][0] /= arg.T_correct; fftw_5D_out[c][1][1][1][0][1] /= arg.T_correct;
						fftw_5D_out[c][1][1][1][1][0] /= arg.T_correct; fftw_5D_out[c][1][1][1][1][1] /= arg.T_correct;
					}
				}
			}
		}
			
		for ( t = 0 ; t < Param->T_final ; t++ ) {
			for ( z = 0 ; z < Param->Z_final ; z++ ) {
				for ( y = 0 ; y < Param->Y_final ; y++ ) {
					for ( x = 0 ; x < Param->X_final ; x++ ) {
						int 	c = coord2_32( 0, t, z, y, x, Param );
						fftw_5D_out[c][0][0][0][0][0] /= arg.U_correct; fftw_5D_out[c][0][0][0][0][1] /= arg.U_correct;
						fftw_5D_out[c][0][0][0][1][0] /= arg.U_correct; fftw_5D_out[c][0][0][0][1][1] /= arg.U_correct;
						fftw_5D_out[c][0][0][1][0][0] /= arg.U_correct; fftw_5D_out[c][0][0][1][0][1] /= arg.U_correct;
						fftw_5D_out[c][0][0][1][1][0] /= arg.U_correct; fftw_5D_out[c][0][0][1][1][1] /= arg.U_correct;
						fftw_5D_out[c][0][1][0][0][0] /= arg.U_correct; fftw_5D_out[c][0][1][0][0][1] /= arg.U_correct;
						fftw_5D_out[c][0][1][0][1][0] /= arg.U_correct; fftw_5D_out[c][0][1][0][1][1] /= arg.U_correct;
						fftw_5D_out[c][0][1][1][0][0] /= arg.U_correct; fftw_5D_out[c][0][1][1][0][1] /= arg.U_correct;
						fftw_5D_out[c][0][1][1][1][0] /= arg.U_correct; fftw_5D_out[c][0][1][1][1][1] /= arg.U_correct;
						fftw_5D_out[c][1][0][0][0][0] /= arg.U_correct; fftw_5D_out[c][1][0][0][0][1] /= arg.U_correct;
						fftw_5D_out[c][1][0][0][1][0] /= arg.U_correct; fftw_5D_out[c][1][0][0][1][1] /= arg.U_correct;
						fftw_5D_out[c][1][0][1][0][0] /= arg.U_correct; fftw_5D_out[c][1][0][1][0][1] /= arg.U_correct;
						fftw_5D_out[c][1][0][1][1][0] /= arg.U_correct; fftw_5D_out[c][1][0][1][1][1] /= arg.U_correct;
						fftw_5D_out[c][1][1][0][0][0] /= arg.U_correct; fftw_5D_out[c][1][1][0][0][1] /= arg.U_correct;
						fftw_5D_out[c][1][1][0][1][0] /= arg.U_correct; fftw_5D_out[c][1][1][0][1][1] /= arg.U_correct;
						fftw_5D_out[c][1][1][1][0][0] /= arg.U_correct; fftw_5D_out[c][1][1][1][0][1] /= arg.U_correct;
						fftw_5D_out[c][1][1][1][1][0] /= arg.U_correct; fftw_5D_out[c][1][1][1][1][1] /= arg.U_correct;
					}
				}
			}
		}


                        if ( Sampling ) {
			       for ( q = 0 ; q <Sampling->obtained.n ; q++ ) {
                                        int     eq = Sampling->obtained.v[q];
                                        if ( nr < Sampling->reject.n && Sampling->reject.v[nr] == q ) {
                                                nr += 1;
                                        }
                                        else {
						b32[0] = arg.def * fftw_5D_out[eq][0][0][0][0][0];
						b32[1] = arg.def * fftw_5D_out[eq][0][0][0][0][1];
						b32[2] = arg.def * fftw_5D_out[eq][0][0][0][1][0];
						b32[3] = arg.def * fftw_5D_out[eq][0][0][0][1][1];
						b32[4] = arg.def * fftw_5D_out[eq][0][0][1][0][0];
						b32[5] = arg.def * fftw_5D_out[eq][0][0][1][0][1];
						b32[6] = arg.def * fftw_5D_out[eq][0][0][1][1][0];
						b32[7] = arg.def * fftw_5D_out[eq][0][0][1][1][1];

						b32[8] = arg.def * fftw_5D_out[eq][0][1][0][0][0];
						b32[9] = arg.def * fftw_5D_out[eq][0][1][0][0][1];
						b32[10] = arg.def * fftw_5D_out[eq][0][1][0][1][0];
						b32[11] = arg.def * fftw_5D_out[eq][0][1][0][1][1];
						b32[12] = arg.def * fftw_5D_out[eq][0][1][1][0][0];
						b32[13] = arg.def * fftw_5D_out[eq][0][1][1][0][1];
						b32[14] = arg.def * fftw_5D_out[eq][0][1][1][1][0];
						b32[15] = arg.def * fftw_5D_out[eq][0][1][1][1][1];

						b32[16] = arg.def * fftw_5D_out[eq][1][0][0][0][0];
						b32[17] = arg.def * fftw_5D_out[eq][1][0][0][0][1];
						b32[18] = arg.def * fftw_5D_out[eq][1][0][0][1][0];
						b32[19] = arg.def * fftw_5D_out[eq][1][0][0][1][1];
						b32[20] = arg.def * fftw_5D_out[eq][1][0][1][0][0];
						b32[21] = arg.def * fftw_5D_out[eq][1][0][1][0][1];
						b32[22] = arg.def * fftw_5D_out[eq][1][0][1][1][0];
						b32[23] = arg.def * fftw_5D_out[eq][1][0][1][1][1];

						b32[24] = arg.def * fftw_5D_out[eq][1][1][0][0][0];
						b32[25] = arg.def * fftw_5D_out[eq][1][1][0][0][1];
						b32[26] = arg.def * fftw_5D_out[eq][1][1][0][1][0];
						b32[27] = arg.def * fftw_5D_out[eq][1][1][0][1][1];
						b32[28] = arg.def * fftw_5D_out[eq][1][1][1][0][0];
						b32[29] = arg.def * fftw_5D_out[eq][1][1][1][0][1];
						b32[30] = arg.def * fftw_5D_out[eq][1][1][1][1][0];
						b32[31] = arg.def * fftw_5D_out[eq][1][1][1][1][1];

                                                n = fwrite( b32, sizeof( float ), 32, out_fp );
                                                if ( n != 32 ) fprintf( stderr, "output error!\n" );
                               		}
                        	}
			}
			else /* Standard */ {
			for ( u = 0 ; u < Param->U_final ; u++ ) {
				for ( t = 0 ; t < Param->T_final ; t++ ) {
					for ( z = 0 ; z < Param->Z_final ; z++ ) {
						for ( y = 0 ; y < Param->Y_final ; y++ ) {
							for ( x = 0 ; x < Param->X_final ; x++ ) {
								int eq = coord2_32( u, t, z, y, x, Param );

						b32[0] = arg.def * fftw_5D_out[eq][0][0][0][0][0];
						b32[1] = arg.def * fftw_5D_out[eq][0][0][0][0][1];
						b32[2] = arg.def * fftw_5D_out[eq][0][0][0][1][0];
						b32[3] = arg.def * fftw_5D_out[eq][0][0][0][1][1];
						b32[4] = arg.def * fftw_5D_out[eq][0][0][1][0][0];
						b32[5] = arg.def * fftw_5D_out[eq][0][0][1][0][1];
						b32[6] = arg.def * fftw_5D_out[eq][0][0][1][1][0];
						b32[7] = arg.def * fftw_5D_out[eq][0][0][1][1][1];

						b32[8] = arg.def * fftw_5D_out[eq][0][1][0][0][0];
						b32[9] = arg.def * fftw_5D_out[eq][0][1][0][0][1];
						b32[10] = arg.def * fftw_5D_out[eq][0][1][0][1][0];
						b32[11] = arg.def * fftw_5D_out[eq][0][1][0][1][1];
						b32[12] = arg.def * fftw_5D_out[eq][0][1][1][0][0];
						b32[13] = arg.def * fftw_5D_out[eq][0][1][1][0][1];
						b32[14] = arg.def * fftw_5D_out[eq][0][1][1][1][0];
						b32[15] = arg.def * fftw_5D_out[eq][0][1][1][1][1];

						b32[16] = arg.def * fftw_5D_out[eq][1][0][0][0][0];
						b32[17] = arg.def * fftw_5D_out[eq][1][0][0][0][1];
						b32[18] = arg.def * fftw_5D_out[eq][1][0][0][1][0];
						b32[19] = arg.def * fftw_5D_out[eq][1][0][0][1][1];
						b32[20] = arg.def * fftw_5D_out[eq][1][0][1][0][0];
						b32[21] = arg.def * fftw_5D_out[eq][1][0][1][0][1];
						b32[22] = arg.def * fftw_5D_out[eq][1][0][1][1][0];
						b32[23] = arg.def * fftw_5D_out[eq][1][0][1][1][1];

						b32[24] = arg.def * fftw_5D_out[eq][1][1][0][0][0];
						b32[25] = arg.def * fftw_5D_out[eq][1][1][0][0][1];
						b32[26] = arg.def * fftw_5D_out[eq][1][1][0][1][0];
						b32[27] = arg.def * fftw_5D_out[eq][1][1][0][1][1];
						b32[28] = arg.def * fftw_5D_out[eq][1][1][1][0][0];
						b32[29] = arg.def * fftw_5D_out[eq][1][1][1][0][1];
						b32[30] = arg.def * fftw_5D_out[eq][1][1][1][1][0];
						b32[31] = arg.def * fftw_5D_out[eq][1][1][1][1][1];

                                                n = fwrite( b32, sizeof( float ), 32, out_fp );
                                                if ( n != 32 ) fprintf( stderr, "output error!\n" );
		
								} // x
							} // y
						} // z
					} // t
				} // u
			} // Standatd

		} break;  // case 5
#endif
	}		

}
