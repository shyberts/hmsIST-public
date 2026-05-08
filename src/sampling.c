#include "util.h"
#include "args.h"

#define COORD( T, Z, Y, X, P) P->coord_choice == 1 ? coord1( T, Z, Y, X, P) : coord2( T, Z, Y, X, P) 
	
void	printSampling( sampling_t* s, arg_t arg, param_t* p ) {

	int	i;

	fprintf( stderr, "%d, %d, %d\n", p->X_final, p->Y_final, p->Z_final );

	fprintf( stderr, "obtained (%d) : \n", s->obtained.n );
	for ( i = 0 ; i < s->obtained.n ; i++ ) {
		double v = s->obtained.v[i];
		switch ( arg.dim ) {
			case 1: fprintf( stderr,"%d ", xloc2( v, p ) ); break;
			case 2: fprintf( stderr,"%d %d ", xloc2( v, p ), yloc2( v, p ) ); break;
			case 3: fprintf( stderr,"%d %d %d ", xloc2( v, p ), yloc2( v, p ), zloc2( v, p ) ); break;
		}
		fprintf( stderr, " ( %d, %d ) \n", i, s->obtained.v[i] );
	}
	fprintf( stderr, "\n\n" );

	fprintf( stderr, "missing (%d) : \n", s->missing.n );
	for ( i = 0 ; i < s->missing.n ; i++ ) fprintf( stderr, " ( %d, %d ) \n", i, s->missing.v[i] );
	fprintf( stderr, "\n\n" );

	fprintf( stderr, "reject (%d) : \n", s->reject.n );
	for ( i = 0 ; i < s->reject.n ; i++ ) fprintf( stderr, " ( %d, %d ) \n", i, s->reject.v[i] );
	fprintf( stderr, "\n\n" );

	fprintf( stderr, "odd_even (%d) : \n", s->odd_even.n );
	for ( i = 0 ; i < s->odd_even.n ; i++ ) fprintf( stderr, " ( %d, %d ) \n", i, s->odd_even.v[i] );
	fprintf( stderr, "\n\n" );
}

double	c1abs( fftw_complex v ) {

	return( sqrt( v[0]*v[0] + v[1]*v[1] ) );
}

double	c2abs( fftw_quart v ) {

	return( sqrt( v[0][0]*v[0][0] + v[0][1]*v[0][1] + v[1][0]*v[1][0] + v[1][1]*v[1][1] ) );
}

double	c3abs( fftw_oct v ) {

	return( sqrt( v[0][0][0]*v[0][0][0] + v[0][0][1]*v[0][0][1] + v[0][1][0]*v[0][1][0] + v[0][1][1]*v[0][1][1] 
		    + v[1][0][0]*v[1][0][0] + v[1][0][1]*v[1][0][1] + v[1][1][0]*v[1][1][0] + v[1][1][1]*v[1][1][1] ) );
}

double	c4abs( fftw_hex v ) {

	return( sqrt( v[0][0][0][0]*v[0][0][0][0] + v[0][0][0][1]*v[0][0][0][1]
		    + v[0][0][1][0]*v[0][0][1][0] + v[0][0][1][1]*v[0][0][1][1] 
		    + v[0][1][0][0]*v[0][1][0][0] + v[0][1][0][1]*v[0][1][0][1]
		    + v[0][1][1][0]*v[0][1][1][0] + v[0][1][1][1]*v[0][1][1][1] 
		    + v[1][0][0][0]*v[1][0][0][0] + v[1][0][0][1]*v[1][0][0][1]
		    + v[1][0][1][0]*v[1][0][1][0] + v[1][0][1][1]*v[1][0][1][1] 
		    + v[1][1][0][0]*v[1][1][0][0] + v[1][1][0][1]*v[1][1][0][1]
		    + v[1][1][1][0]*v[1][1][1][0] + v[1][1][1][1]*v[1][1][1][1] ) );
}



void	samplingFromZero( void* data_in, param_t* p, arg_t arg, sampling_t* s ) {

	switch ( arg.dim ) {
		case 1: {
                        fftw_complex    *fftw_in = (fftw_complex*) data_in;

			int	i, k, n, x;
			ivect_t	l_obt;

			l_obt.v = NULL;

			l_obt.v = malloc( (p->N_final+1) * sizeof(int) ); l_obt.n = 0;

			i = 0;
			for ( x = 0 ; x < (p->X_final) ;  x++ )  {
				if ( c1abs( fftw_in[ COORD( 0, 0, 0, x, p ) ] ) != 0 ) {
					l_obt.v[l_obt.n] = COORD( 0, 0, 0, x, p ); l_obt.n += 1;
					s->obtained.v[i] = COORD( 0, 0, 0, x, p ); s->obtained.n += 1;
					s->odd_even.v[i] = (x+1) % 2; s->odd_even.n += 1;
					i += 1;
				}
			}
	
			l_obt.v[l_obt.n] = COORD( 0, 0, 0, p->X_final, p ); l_obt.n += 1;

			qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

			i = k = 0;
			for ( x = 0 ; x < p->X_final ; x++ ) {
				int c = COORD( 0, 0, 0, x, p );
				if ( c != l_obt.v[i] ) {
					if ( i ) {
						if ( l_obt.v[i-1] != l_obt.v[i] ) {
							s->missing.v[k++] = c; s->missing.n += 1;
						}
					}
					else {
						s->missing.v[k++] = c; s->missing.n += 1;
					}
				}
				else {
					i++;
				}
			}

			free( l_obt.v ); l_obt.v = NULL;

			break;
		}
		case 2 : {
                        fftw_quart    *fftw_in = (fftw_quart*) data_in;

			int	i, k, n, x, y;
			ivect_t	l_obt;


			l_obt.v = NULL;

			l_obt.v = malloc( (p->N_final+1) * sizeof(int) ); l_obt.n = 0;


			i = 0;
			for ( y = 0 ; y < (p->Y_final) ;  y++ )  {
				for ( x = 0 ; x < (p->X_final) ;  x++ )  {
					if ( c2abs( fftw_in[ COORD( 0, 0, y, x, p ) ] ) != 0 ) {
						l_obt.v[l_obt.n] = COORD( 0, 0, y, x, p ); l_obt.n += 1;
						s->obtained.v[i] = COORD( 0, 0, y, x, p ); s->obtained.n += 1;
						s->odd_even.v[i] = (x+1) % 2; s->odd_even.n += 1;
						i += 1;
					}
				}
			}

	
			l_obt.v[l_obt.n] = COORD( 0, 0, p->Y_final, p->X_final, p ); l_obt.n += 1;

			qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

			i = k = 0;
			for ( y = 0 ; y < p->Y_final ; y++ ) {
				for ( x = 0 ; x < p->X_final ; x++ ) {
					int c = COORD( 0, 0, y, x, p );
					if ( c != l_obt.v[i] ) {
						if ( i ) {
							if ( l_obt.v[i-1] != l_obt.v[i] ) {
								s->missing.v[k++] = c; s->missing.n += 1;
							}
						}
						else {
							s->missing.v[k++] = c; s->missing.n += 1;
						}
					}
					else {
						i++;
					}
				}
			}


			free( l_obt.v ); l_obt.v = NULL;

			break;
		}
		case 3 : {
                        fftw_oct    *fftw_in = (fftw_oct*) data_in;

			int	i, k, n, x, y, z;
			ivect_t	l_obt;


			l_obt.v = NULL;

			l_obt.v = malloc( (p->N_final+1) * sizeof(int) ); l_obt.n = 0;


			i = 0;
			for ( z = 0 ; z < (p->Z_final) ;  z++ )  {
				for ( y = 0 ; y < (p->Y_final) ;  y++ )  {
					for ( x = 0 ; x < (p->X_final) ;  x++ )  {
						if ( c3abs( fftw_in[ COORD( 0, z, y, x, p ) ] ) != 0 ) {
							l_obt.v[l_obt.n] = COORD( 0, z, y, x, p ); l_obt.n += 1;
							s->obtained.v[i] = COORD( 0, z, y, x, p ); s->obtained.n += 1;
							s->odd_even.v[i] = (x+1) % 2; s->odd_even.n += 1;
							i += 1;
						}
					}
				}
			}

	
			l_obt.v[l_obt.n] = COORD( 0, p->Z_final, p->Y_final, p->X_final, p ); l_obt.n += 1;

			qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

			i = k = 0;
			for ( z = 0 ; z < p->Z_final ; z++ ) {
				for ( y = 0 ; y < p->Y_final ; y++ ) {
					for ( x = 0 ; x < p->X_final ; x++ ) {
						int c = COORD( 0, z, y, x, p );
						if ( c != l_obt.v[i] ) {
							if ( i ) {
								if ( l_obt.v[i-1] != l_obt.v[i] ) {
									s->missing.v[k++] = c; s->missing.n += 1;
								}
							}
							else {
								s->missing.v[k++] = c; s->missing.n += 1;
							}
						}
						else {
							i++;
						}
					}
				}
			}


			free( l_obt.v ); l_obt.v = NULL;

			break;
		}
		case 4 : {
                        fftw_hex    *fftw_in = (fftw_hex*) data_in;

			int	i, k, n, x, y, z, t;
			ivect_t	l_obt;


			l_obt.v = NULL;

			l_obt.v = malloc( (p->N_final+1) * sizeof(int) ); l_obt.n = 0;


			i = 0;
			for ( t = 0 ; t < (p->T_final) ;  t++ )  {
				for ( z = 0 ; z < (p->Z_final) ;  z++ )  {
					for ( y = 0 ; y < (p->Y_final) ;  y++ )  {
						for ( x = 0 ; x < (p->X_final) ;  x++ )  {
							if ( c4abs( fftw_in[ COORD( t, z, y, x, p ) ] ) != 0 ) {
								l_obt.v[l_obt.n] = COORD( t, z, y, x, p ); l_obt.n += 1;
								s->obtained.v[i] = COORD( t, z, y, x, p ); s->obtained.n += 1;
								s->odd_even.v[i] = (x+1) % 2; s->odd_even.n += 1;
								i += 1;
							}
						}
					}
				}
			}

	
			l_obt.v[l_obt.n] = COORD( p->T_final, p->Z_final, p->Y_final, p->X_final, p ); l_obt.n += 1;

			qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

			i = k = 0;
			for ( t = 0 ; t < p->T_final ; t++ ) {
				for ( z = 0 ; z < p->Z_final ; z++ ) {
					for ( y = 0 ; y < p->Y_final ; y++ ) {
						for ( x = 0 ; x < p->X_final ; x++ ) {
							int c = COORD( t, z, y, x, p );
							if ( c != l_obt.v[i] ) {
								if ( i ) {
									if ( l_obt.v[i-1] != l_obt.v[i] ) {
										s->missing.v[k++] = c; s->missing.n += 1;
									}
								}
								else {
									s->missing.v[k++] = c; s->missing.n += 1;
								}
							}
							else {
								i++;
							}
						}
					}
				}
			}


			free( l_obt.v ); l_obt.v = NULL;

			break;
		}

	}
			
}

void	setAuto_sampling( arg_t *arg )
{
	FILE	*fp = NULL;
	int	x;
	int	max_x = -1; int	min_x = 10000000;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	while( fscanf( fp, "%d", &x ) == 1 ) {
		if ( x > max_x ) max_x = x; if ( x < min_x ) min_x = x;
	}

	if ( arg->auto_ref ) arg->ref = min_x;
	arg->X_final = max_x + (1-arg->ref);

	fclose( fp );
}

void	read_sampling_direct( sampling_t *s, param_t *p, arg_t *arg )
{
	FILE	*fp = NULL;
	int	i, k, n, x, y;
	ivect_t	l_obt;

	l_obt.v = NULL;

	l_obt.v = malloc( (p->N_final+1) * sizeof(int) ); l_obt.n = 0;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	i = 0;
	while( fscanf( fp, "%d", &y ) == 1 ) {
		y -= (arg->ref); if ( y < 0 || (p->Y_final)-1+(arg->ref) < y && !(arg->override_bounds) ) {
			fprintf( stderr, "y not in the interval [%0d, %0d], is %0d\n",\
				 (arg->ref), (p->Y_final)-(1-arg->ref), (y+arg->ref) );
			exit( 1 );
		}
		if ( y < 0 || (p->Y_final)-(1-arg->ref) < y ) {
			for ( x = 0 ; x < p->X_final ; x++ ) { 
				s->reject.v[s->reject.n] = i++ ; s->reject.n += 1;
			}
		}
		else {
			for ( x = 0 ; x < p->X_final ; x++ ) { 
				l_obt.v[l_obt.n] = COORD( 0, 0, y, x, p ); l_obt.n += 1;
			}
		}
		for ( x = 0 ; x < p->X_final ; x++ ) { 
			s->obtained.v[s->obtained.n] = COORD( 0, 0, y, x, p ); s->obtained.n += 1;
		}
		for ( x = 0 ; x < p->X_final ; x++ ) {
			s->odd_even.v[s->odd_even.n] = (y+1) % 2; s->odd_even.n += 1;
		}
	}

	l_obt.v[l_obt.n] = COORD( 0, 0, p->Y_final, p->X_final, p ); l_obt.n += 1;

	qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

	i = k = 0;
	for ( y = 0 ; y < p->Y_final ; y++ ) {
		for ( x = 0 ; x < p->X_final ; x++ ) { 
			int c = COORD( 0, 0, y, x, p );
			if ( c != l_obt.v[i] ) {
				if ( i ) {
					if ( l_obt.v[i-1] != l_obt.v[i] ) {
						s->missing.v[k++] = c; s->missing.n += 1;
					}
				}
				else {
					s->missing.v[k++] = c; s->missing.n += 1;
				}
			}
			else {
				i++;
			}
		}
	}


	free( l_obt.v ); l_obt.v = NULL;

	fclose ( fp );

	return;
}

void	read_sampling( sampling_t *s, param_t *p, arg_t *arg )
{
	FILE	*fp = NULL;
	int	i, k, n, x;
	ivect_t	l_obt;

	l_obt.v = NULL;

	l_obt.v = malloc( 100*(p->N_final+1) * sizeof(int) ); l_obt.n = 0;

//	fprintf( stderr, "ENTER read_sampling, %s\n", arg->file_name );

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	i = 0;
	while( fscanf( fp, "%d", &x ) == 1 ) {
		x -= (arg->ref); if ( x < 0 || (p->X_final)-1+(arg->ref) < x && !(arg->override_bounds) ) {
			fprintf( stderr, "x not in the interval [%0d, %0d], is %0d\n",\
				 (arg->ref), (p->X_final)-(1-arg->ref), (x+arg->ref) );
			exit( 1 );
		}
		if ( x < 0 || (p->X_final)-(1-arg->ref) < x ) {
			s->reject.v[s->reject.n] = i ; s->reject.n += 1;
		}
		else {
			l_obt.v[l_obt.n] = COORD( 0, 0, 0, x, p ); l_obt.n += 1;
		}
		s->obtained.v[i] = COORD( 0, 0, 0, x, p ); s->obtained.n += 1;
		s->odd_even.v[i] = (x+1) % 2; s->odd_even.n += 1;
		i += 1;
	}


	l_obt.v[l_obt.n] = COORD( 0, 0, 0, p->X_final, p ); l_obt.n += 1;

	qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

	i = k = 0;
	for ( x = 0 ; x < p->X_final ; x++ ) {
		int c = COORD( 0, 0, 0, x, p );
		if ( c != l_obt.v[i] ) {
			s->missing.v[k++] = c; s->missing.n += 1;
		}
		else {
			while ( l_obt.v[i] == l_obt.v[i+1] && i < l_obt.n ) i++;
			i++;
		}
	}


	free( l_obt.v ); l_obt.v = NULL;

	fclose ( fp );

	return;
}

void	setAuto_2D_sampling( arg_t *arg )
{
	FILE	*fp = NULL;
	int	x, y;
	int	max_x = -1; int	min_x = 10000000;
	int	max_y = -1; int	min_y = 10000000;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	while( fscanf( fp, "%d %d", &x, &y ) == 2 ) {
		if ( x > max_x ) max_x = x; if ( x < min_x ) min_x = x;
		if ( y > max_y ) max_y = y; if ( y < min_y ) min_y = y;
	}

	if ( arg->auto_ref ) {
		if ( min_x != min_y ) { fprintf( stderr, "Inconsistent initial point setting\n" ); exit(1); }
		arg->ref = min_x;
	}
	arg->X_final = max_x + (1-arg->ref);
	arg->Y_final = max_y + (1-arg->ref);

	fclose( fp );
}

void	read_2D_sampling_direct( sampling_t *s, param_t *p, arg_t *arg )
{
	FILE	*fp = NULL;
	int	i, k, n, x, y, z;
	ivect_t	l_obt;

if (arg->debug) fprintf( stderr, "Entering read_2D_sampling_direct\n" );

	l_obt.v = malloc( p->N_final * sizeof(int) ); l_obt.n = 0;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

if ( arg->debug) fprintf( stderr, " p->X_final = %d ; p->Y_final = %d ; p->N_final = %d ; p->N_final = %d\n", p->X_final, p->Y_final, p->Z_final, p->N_final);

	i = 0;
	while( fscanf( fp, "%d %d", &y, &z ) == 2 ) {


		y -= (arg->ref); if ( y < 0 || (p->Y_final)-1+(arg->ref) < y && !(arg->override_bounds) ) {
			fprintf( stderr, "y not in the interval [%0d, %0d], is %0d\n",\
				 (arg->ref), (p->Y_final)-(1-arg->ref), (y+arg->ref) );
			exit( 1 );
		}
		z -= (arg->ref); if ( z < 0 || (p->Z_final)-1+(arg->ref) < z && !(arg->override_bounds) ) {
			fprintf( stderr, "z not in the interval [%0d, %0d], is %0d\n",\
				 (arg->ref),  (p->Z_final)-(1-arg->ref), (z+arg->ref) );
			exit( 1 );
		}
		if ( y < 0 || (p->Y_final)-1+(arg->ref) < y || z < 0 || (p->Z_final)-1+(arg->ref) < z ) {
			for ( x = 0; x < (p->X_final); x++ ) {
				s->reject.v[s->reject.n] = i++ ; s->reject.n += 1;
			}
		}
		else {
			for ( x = 0; x < (p->X_final); x++ ) {
				 l_obt.v[l_obt.n] = COORD( 0, z, y, x, p ); l_obt.n += 1;
			}
		}
		for ( x = 0 ; x < p->X_final ; x++ ) { 
			s->obtained.v[s->obtained.n] = COORD( 0, z, y, x, p ); s->obtained.n += 1;
		}
		for ( x = 0 ; x < p->X_final ; x++ ) {
			s->odd_even.v[s->odd_even.n] = (y+1)*(z+1) % 2; s->odd_even.n += 1;
		}
	}

if ( arg->debug ) fprintf( stderr, "l_obt.n = %d, s->obtained.n = %d, s->reject.n = %d\n", l_obt.n, s->obtained.n, s->reject.n );

	fclose( fp );

	l_obt.v[l_obt.n] = COORD( 0, p->Z_final, p->Y_final, p->X_final, p ); l_obt.n += 1;

if ( arg->debug ) fprintf( stderr, "Before qsort\n" );

	qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

if ( arg->debug ) fprintf( stderr, "After qsort\n" );

	i = k = 0;
	for ( z = 0 ; z < p->Z_final ; z++ ) {
		for ( y = 0 ; y < p->Y_final ; y++ ) {
			for ( x = 0 ; x < p->X_final ; x++ ) {
				int c = COORD( 0, z, y, x, p );
				if ( c != l_obt.v[i] ) {
					if ( i ) {
						if ( l_obt.v[i-1] != l_obt.v[i] ) {
				 			s->missing.v[k++] = c; s->missing.n += 1;
						}
					}
					else {
						s->missing.v[k++] = c; s->missing.n += 1;
					}
				}
				else {
					i++;
				}
			}
		}
	}

if (arg->debug) fprintf( stderr, "Exiting read_2D_sampling_direct\n" );

	free( l_obt.v ); l_obt.v = NULL;


	return;
}

void	read_2D_sampling( sampling_t *s, param_t *p, arg_t *arg )
{
	FILE	*fp = NULL;
	int	i, k, n, x, y;
	ivect_t	l_obt;

	l_obt.v = malloc( p->N_final * sizeof(int) ); l_obt.n = 0;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	i = 0;
	while( fscanf( fp, "%d %d", &x, &y ) == 2 ) {
		x -= (arg->ref); if ( x < 0 || (p->X_final)-1+(arg->ref) < x && !(arg->override_bounds) ) {
			fprintf( stderr, "x not in the interval [%0d, %0d], is %0d\n",\
				 (arg->ref), (p->X_final)-(1-arg->ref), (x+arg->ref) );
			exit( 1 );
		}
		y -= (arg->ref); if ( y < 0 || (p->Y_final)-1+(arg->ref) < y && !(arg->override_bounds) ) {
			fprintf( stderr, "y not in the interval [%0d, %0d], is %0d\n",\
				 (arg->ref),  (p->Y_final)-(1-arg->ref), (y+arg->ref) );
			exit( 1 );
		}
		if ( x < 0 || (p->X_final)-1+(arg->ref) < x || y < 0 || (p->Y_final)-1+(arg->ref) < y ) {
			s->reject.v[s->reject.n] = i ; s->reject.n += 1;
		}
		else {
			l_obt.v[l_obt.n] = COORD( 0, 0, y, x, p ); l_obt.n += 1;
		}
		s->obtained.v[i] = COORD( 0, 0, y, x, p ); s->obtained.n += 1;
		s->odd_even.v[i] = (x+1)*(y+1) % 2; s->odd_even.n += 1;
		i += 1;
	}

	fclose( fp );

	l_obt.v[l_obt.n] = COORD( 0, 0, p->Y_final, p->X_final, p ); l_obt.n += 1;

	qsort( (void*) l_obt.v, l_obt.n , sizeof(int), CmpInt );

	i = k = 0;
	for ( y = 0 ; y < p->Y_final ; y++ ) {
		for ( x = 0 ; x < p->X_final ; x++ ) {
			int c = COORD( 0, 0, y, x, p );
			if ( c != l_obt.v[i] ) {
				if ( i ) {
					if ( l_obt.v[i-1] != l_obt.v[i] ) {
						s->missing.v[k++] = c; s->missing.n += 1;
					}
				}
				else {
					s->missing.v[k++] = c; s->missing.n += 1;
				}
			}
			else {
				i++;
			}
		}
	}

	free( l_obt.v ); l_obt.v = NULL;


	return;
}

void	setAuto_3D_sampling( arg_t *arg )
{
	FILE	*fp = NULL;
	int	x, y, z;
	int	max_x = -1; int	min_x = 10000000;
	int	max_y = -1; int	min_y = 10000000;
	int	max_z = -1; int	min_z = 10000000;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	while( fscanf( fp, "%d %d %d", &x, &y, &z ) == 3 ) {
		if ( x > max_x ) max_x = x; if ( x < min_x ) min_x = x;
		if ( y > max_y ) max_y = y; if ( y < min_y ) min_y = y;
		if ( z > max_z ) max_z = z; if ( z < min_z ) min_z = z;
	}

	if ( arg->auto_ref ) {
		if ( min_x != min_y || min_x != min_z ) { fprintf( stderr, "Inconsistent initial point setting\n" ); exit(1); }
		arg->ref = min_x;
	}
	arg->X_final = max_x + (1-arg->ref);
	arg->Y_final = max_y + (1-arg->ref);
	arg->Z_final = max_z + (1-arg->ref);

	fclose( fp );
}

void	read_3D_sampling_direct( sampling_t *s, param_t *p, arg_t *arg )
{
	FILE	*fp = NULL;
	int	i, k, n, x, y, z, t;
	ivect_t	l_obt;

if (arg->debug) fprintf( stderr, "Entering read_3D_sampling_direct\n" );

	l_obt.v = malloc( p->N_final * sizeof(int) ); l_obt.n = 0;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

if ( arg->debug) fprintf( stderr, " p->X_final = %d ; p->Y_final = %d ; p->Z_final = %d ;  p->T_final = %d ; p->N_final = %d\n", p->X_final, p->Y_final, p->Z_final, p->T_final, p->N_final);
	i = 0;
	while( fscanf( fp, "%d %d %d", &y, &z, &t ) == 3 ) {
		y -= (arg->ref); if ( y < 0 || (p->Y_final)-1+(arg->ref) < y && !(arg->override_bounds) ) {
			fprintf( stderr, "y not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->Y_final)-(1-arg->ref), (y+arg->ref) );
			exit( 1 );
		}
		z -= (arg->ref); if ( z < 0 || (p->Z_final)-1+(arg->ref) < z && !(arg->override_bounds) ) {
			fprintf( stderr, "z not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->Z_final)-(1-arg->ref), (z+arg->ref) );
			exit( 1 );
		}
		t -= (arg->ref); if ( t < 0 || (p->T_final)-1+(arg->ref) < t && !(arg->override_bounds) ) {
			fprintf( stderr, "t not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->T_final)-(1-arg->ref), (t+arg->ref) );
			exit( 1 );
		}
		if ( y < 0 || (p->Y_final)-1+(arg->ref) < y || z < 0 || (p->Z_final)-1+(arg->ref) < z || t < 0 || (p->T_final)-1+(arg->ref) < t ) {
			for ( x = 0; x < (p->X_final); x++ ) {
				s->reject.v[s->reject.n] = i++ ; s->reject.n += 1;
			}
		}
		else {
			for ( x = 0; x < (p->X_final); x++ ) {
				 l_obt.v[l_obt.n] = COORD( t, z, y, x, p ); l_obt.n += 1;
			}
		}
		for ( x = 0 ; x < p->X_final ; x++ ) { 
			s->obtained.v[s->obtained.n] = COORD( t, z, y, x, p ); s->obtained.n += 1;
		}
		for ( x = 0 ; x < p->X_final ; x++ ) {
			s->odd_even.v[s->odd_even.n] = (y+1)*(z+1)*(t+1) % 2; s->odd_even.n += 1;
		}
	}

if ( arg->debug ) fprintf( stderr, "l_obt.n = %d, s->obtained.n = %d, s->reject.n = %d\n", l_obt.n, s->obtained.n, s->reject.n );

	fclose( fp );

	l_obt.v[l_obt.n] = COORD( p->T_final, p->Z_final, p->Y_final, p->X_final, p ); l_obt.n += 1;

if ( arg->debug ) fprintf( stderr, "Before qsort\n" );

	qsort( (void*) l_obt.v, l_obt.n, sizeof(int), CmpInt );

if ( arg->debug ) fprintf( stderr, "After qsort\n" );

	i = k = 0;
	for ( t = 0 ; t < p->T_final ; t++ ) {
if (arg->debug) fprintf( stderr, "t = %d/%d\n", t, p->T_final );
		for ( z = 0 ; z < p->Z_final ; z++ ) {
			for ( y = 0 ; y < p->Y_final ; y++ ) {
				for ( x = 0 ; x < p->X_final ; x++ ) {
					int c = COORD( t, z, y, x, p );
					if ( c != l_obt.v[i] ) {
						if ( i ) {
							if ( l_obt.v[i-1] != l_obt.v[i] ) {
								s->missing.v[k++] = c; s->missing.n += 1;
							}
						}
						else {
							s->missing.v[k++] = c; s->missing.n += 1;
						}
					}
					else {
						i++;
					}
				}
			}
		}
	}


	free( l_obt.v ); l_obt.v = NULL;

if (arg->debug) fprintf( stderr, "Exiting read_3D_sampling_direct\n" );

	return;
}

void	read_3D_sampling( sampling_t *s, param_t *p, arg_t *arg )
{
	FILE	*fp = NULL;
	int	i, k, n, x, y, z;
	ivect_t	l_obt;

	l_obt.v = malloc( p->N_final * sizeof(int) ); l_obt.n = 0;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	i = 0;
	while( fscanf( fp, "%d %d %d", &x, &y, &z ) == 3 ) {
		x -= (arg->ref); if ( x < 0 || (p->X_final)-1+(arg->ref) < x && !(arg->override_bounds) ) {
			fprintf( stderr, "x not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->X_final)-(1-arg->ref), (x+arg->ref) );
			exit( 1 );
		}
		y -= (arg->ref); if ( y < 0 || (p->Y_final)-1+(arg->ref) < y && !(arg->override_bounds) ) {
			fprintf( stderr, "y not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->Y_final)-(1-arg->ref), (y+arg->ref) );
			exit( 1 );
		}
		z -= (arg->ref); if ( z < 0 || (p->Z_final)-1+(arg->ref) < z && !(arg->override_bounds) ) {
			fprintf( stderr, "z not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->Z_final)-(1-arg->ref), (z+arg->ref) );
			exit( 1 );
		}
		if ( x < 0 || (p->X_final)-1+(arg->ref) < x || y < 0 || (p->Y_final)-1+(arg->ref) < y || z < 0 || (p->Z_final)-1+(arg->ref) < z ) {
			s->reject.v[s->reject.n] = i ; s->reject.n += 1;
		}
		else {
			l_obt.v[l_obt.n] = COORD( 0, z, y, x, p ); l_obt.n += 1;
		}
		s->obtained.v[i] = COORD( 0, z, y, x, p ); s->obtained.n += 1;
		s->odd_even.v[i] = (x+1)*(y+1)*(z+1) % 2; s->odd_even.n += 1;
		i += 1;
	}

	fclose( fp );

	l_obt.v[l_obt.n] = COORD( 0, p->Z_final, p->Y_final, p->X_final, p ); l_obt.n += 1;

	qsort( (void*) l_obt.v, l_obt.n, sizeof(int), CmpInt );

	i = k = 0;
	for ( z = 0 ; z < p->Z_final ; z++ ) {
		for ( y = 0 ; y < p->Y_final ; y++ ) {
			for ( x = 0 ; x < p->X_final ; x++ ) {
				int c = COORD( 0, z, y, x, p );
				if ( c != l_obt.v[i] ) {
					if ( i ) {
						if ( l_obt.v[i-1] != l_obt.v[i] ) {
							s->missing.v[k++] = c; s->missing.n += 1;
						}
					}
					else {
						s->missing.v[k++] = c; s->missing.n += 1;
					}
				}
				else {
					i++;
				}
			}
		}
	}

	free( l_obt.v ); l_obt.v = NULL;


	return;
}

void	setAuto_4D_sampling( arg_t *arg )
{
	FILE	*fp = NULL;
	int	x, y, z, t;
	int	max_x = -1; int	min_x = 10000000;
	int	max_y = -1; int	min_y = 10000000;
	int	max_z = -1; int	min_z = 10000000;
	int	max_t = -1; int	min_t = 10000000;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	while( fscanf( fp, "%d %d %d %d", &x, &y, &z, &t ) == 4 ) {
		if ( x > max_x ) max_x = x; if ( x < min_x ) min_x = x;
		if ( y > max_y ) max_y = y; if ( y < min_y ) min_y = y;
		if ( z > max_z ) max_z = z; if ( z < min_z ) min_z = z;
		if ( t > max_t ) max_t = t; if ( t < min_t ) min_t = t;
	}

	if ( arg->auto_ref ) {
		if ( min_x != min_y || min_x != min_z || min_x != min_t ) { fprintf( stderr, "Inconsistent initial point setting\n" ); exit(1); }
		arg->ref = min_x;
	}
	arg->X_final = max_x + (1-arg->ref);
	arg->Y_final = max_y + (1-arg->ref);
	arg->Z_final = max_z + (1-arg->ref);
	arg->T_final = max_t + (1-arg->ref);

	fclose( fp );
}

void	read_4D_sampling( sampling_t *s, param_t *p, arg_t *arg )
{
	FILE	*fp = NULL;
	int	i, k, n, x, y, z, t;
	ivect_t	l_obt;

	l_obt.v = malloc( p->N_final * sizeof(int) ); l_obt.n = 0;

	if ( (fp = fopen( arg->file_name, "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", arg->file_name );
		exit( 1 );
	}

	i = 0;
	while( fscanf( fp, "%d %d %d %d", &x, &y, &z, &t ) == 4 ) {
		x -= (arg->ref); if ( x < 0 || (p->X_final)-1+(arg->ref) < x && !(arg->override_bounds) ) {
			fprintf( stderr, "x not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->X_final)-(1-arg->ref), (x+arg->ref) );
			exit( 1 );
		}
		y -= (arg->ref); if ( y < 0 || (p->Y_final)-1+(arg->ref) < y && !(arg->override_bounds) ) {
			fprintf( stderr, "y not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->Y_final)-(1-arg->ref), (y+arg->ref) );
			exit( 1 );
		}
		z -= (arg->ref); if ( z < 0 || (p->Z_final)-1+(arg->ref) < z && !(arg->override_bounds) ) {
			fprintf( stderr, "z not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->Z_final)-(1-arg->ref), (z+arg->ref) );
			exit( 1 );
		}
		t -= (arg->ref); if ( t < 0 || (p->T_final)-1+(arg->ref) < t && !(arg->override_bounds) ) {
			fprintf( stderr, "a not in the interval [%0d %0d], is %0d\n",\
				 (arg->ref), (p->T_final)-(1-arg->ref), (t+arg->ref) );
			exit( 1 );
		}
		if ( x < 0 || (p->X_final)-1+(arg->ref) < x || y < 0 || (p->Y_final)-1+(arg->ref) < y ||
		     z < 0 || (p->Z_final)-1+(arg->ref) < z || t < 0 || (p->T_final)-1+(arg->ref) < t ) {
			s->reject.v[s->reject.n] = i ; s->reject.n += 1;
		}
		else {
			l_obt.v[l_obt.n] = COORD( t, z, y, x, p ); l_obt.n += 1;
		}
		s->obtained.v[i] = COORD( t, z, y, x, p ); s->obtained.n += 1;
		s->odd_even.v[i] = (x+1)*(y+1)*(z+1)*(t+1) % 2; s->odd_even.n += 1;
		i += 1;
	}

	fclose( fp );

	l_obt.v[l_obt.n] = COORD( p->T_final, p->Z_final, p->Y_final, p->X_final, p ); l_obt.n += 1;

	qsort( (void*) l_obt.v, l_obt.n, sizeof(int), CmpInt );

	i = k = 0;
	for ( t = 0 ; t < p->T_final ; t++ ) {
		for ( z = 0 ; z < p->Z_final ; z++ ) {
			for ( y = 0 ; y < p->Y_final ; y++ ) {
				for ( x = 0 ; x < p->X_final ; x++ ) {
					int c = COORD( t, z, y, x, p );
					if ( c != l_obt.v[i] ) {
						if ( i ) {
							if ( l_obt.v[i-1] != l_obt.v[i] ) {
								s->missing.v[k++] = c; s->missing.n += 1;
							}
						}
						else {
							s->missing.v[k++] = c; s->missing.n += 1;
						}
					}
					else {
						i++;
					}
				}
			}
		}
	}

 	// printSampling( s );

	free( l_obt.v ); l_obt.v = NULL;


	return;
}

