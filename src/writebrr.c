#include "util.h"

#include "args.h"
#include "bruker.h"

void	writeBrr( FILE *out_fp, void* data_out, bruker_t* Bruker, param_t* Param, arg_t arg, sampling_t* Sampling)
{
	int	i, k, n;
	int	d, x, y, z, t;
	int     x_start;
	int     d_start;
	int	q, nr = 0;

	switch ( arg.dim ) {
		case 1: {
			fftw_complex	*fftw_out = (fftw_complex*) data_out;

			long    x_Nblock =  Bruker->X_final/Bruker->X_xdim;
			long    d_Nblock =  Bruker->D_final/Bruker->D_xdim;

			long    smx_int = (long) ( Bruker->D_xdim * Bruker->X_xdim );
			long    smx_bytes = (long) ( smx_int * sizeof(int) );
			int     *smx_r;

			smx_r = (int*) malloc( (size_t) smx_bytes );

			for ( x_start = 0 ; x_start < Bruker->X_final ; x_start += Bruker->X_xdim ) {
				long    x_block =  x_start/Bruker->X_xdim;

				for ( d_start = 0 ; d_start < Bruker->D_final ; d_start += Bruker->D_xdim ) {
					long    d_block =  d_start/Bruker->D_xdim;
					long    start_pos = (long) (x_block*d_Nblock + d_block) * smx_bytes;

					for ( x = x_start ;  x < (x_start+Bruker->X_xdim) ; x += 1 ) {
						for ( d = d_start ;  d < (d_start+Bruker->D_xdim) ; d += 1 ) {

							int     i = ((x-x_start)*Bruker->D_xdim + (d-d_start));
							int     k = d*Param->twoX_final + (x/2);

							if ( x%2 == 0 ) smx_r[i] = ((int) fftw_out[k][0]) * arg.def;
							if ( x%2 == 1 ) smx_r[i] = ((int) fftw_out[k][1]) * arg.def;
						}
					}

					fseek( out_fp, (long) start_pos, SEEK_SET );

					n = fwrite( smx_r, sizeof( int ), smx_int, out_fp );
					if ( n != smx_int ) fprintf( stderr, "input error!\n" );

				}
			}
							
		} break;
#if (0)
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
#endif
	}		

}
