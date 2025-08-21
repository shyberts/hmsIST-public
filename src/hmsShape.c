#include "util.h"

#include "args.h"
#include "args_hmsShape.h"
#include "readShape.h"
#include "readheader.h"

void	doShape( double* shape, int* picked, param_t *p, arg_t arg ) {

	int	i, c;

	for ( i = 0; i < arg.noToBePicked; i++ ) {
		long double 	Sum = 0.0;
		long double 	partialSum = 0.0;
		long double	target;

		for ( c = 0; c < p->ft_end; c++ ) Sum += shape[c];
		target = Sum * drand48();

		for ( c = 0; c < p->ft_end; c++ ) {
			partialSum += shape[c];
			if ( partialSum >= target ) {
				picked[i] = c;
				shape[c] = 0.0;
				break;
			}
		}

	}
}

void	writeShape( int* picked, param_t *p, arg_t arg ) {

	int	i, c, x, y, z, t;
	FILE	*out_fp = stdout;

	if ( strcmp( arg.out_name, "" ) ) {
		if ( (out_fp = fopen( arg.out_name, "w")) == NULL ) {
			fprintf( stderr, "Cannot write file %s!\n", arg.out_name );
			exit( 1 );
		}
	}

	for ( i = 0; i < arg.noToBePicked; i++ ) {
		c = picked[i];
		switch ( arg.dim ) {
			case 1:	{
				x = xloc1( c, p );
				fprintf( out_fp, "%4d\n", x );
			} break;
			case 2:	{
				x = xloc1( c, p ); y = yloc1( c, p );
				fprintf( out_fp, "%4d %4d\n", x, y );
			} break;
			case 3:	{
				x = xloc1( c, p ); y = yloc1( c, p ); z = zloc1( c, p );
				fprintf( out_fp, "%4d %4d %4d\n", x, y, z );
			} break;
			case 4:	{
				x = xloc1( c, p ); y = yloc1( c, p ); z = zloc1( c, p ); t = tloc1( c, p );
				fprintf( out_fp, "%4d %4d %4d %4d\n", x, y, z, t );
			} break;
		}
	}
}

int	main( int argc, char** argv)
{
	float		fdata[512];
	double		*shape;
	int		*picked;

	FILE		*in_fp = stdin;

	param_t		*Param;
	arg_t		arg;

	int		i;
	int		dummy_i = 0;

	Param = (param_t*) malloc( sizeof( param_t ) );

	/* configure arg and Param */ {

		arg_init( &arg );

		arg_scan( &arg, argc, argv);

		if ( strcmp( arg.in_name, "" ) ) {
			if ( (in_fp = fopen( arg.in_name, "r")) == NULL ) {
				fprintf( stderr, "Cannot find file %s!\n", arg.in_name );
				exit( 1 );
			}
		}

fprintf( stderr, ">%s<, 0x%p\n", arg.in_name, in_fp );

		dummy_i = fread( fdata, sizeof( float ), 512, in_fp );
fprintf( stderr, "point 2\n" );

		read_shape_header( fdata, Param, &arg ); 
fprintf( stderr, "point 3\n" );


		Param->X_final = arg.X_final;
		Param->Y_final = arg.Y_final;
		Param->Z_final = arg.Z_final;
		Param->T_final = arg.T_final;
		Param->twoX_final = 1*arg.X_final;
		Param->twoY_final = 1*arg.Y_final;
		Param->twoZ_final = 1*arg.Z_final;
		Param->twoT_final = 1*arg.T_final;

fprintf( stderr,"Param->Y_init = %d, Param->Y_final = %d, Param->X_init = %d, Param->X_final = %d \n",Param->Y_init, Param->Y_final, Param->X_init, Param->X_final );

		switch ( arg.dim ) {
			case 1:	{
				Param->ft_end = Param->N_final = Param->X_final;
			} break;
			case 2:	{
				Param->ft_end = Param->N_final = Param->X_final * Param->Y_final;
			} break;
			case 3:	{
				Param->ft_end = Param->N_final = Param->X_final * Param->Y_final * Param->Z_final;
			} break;
			case 4:	{
				Param->ft_end = Param->N_final = Param->X_final * Param->Y_final * Param->Z_final * Param->T_final;
			} break;
		}

fprintf( stderr, "point 0\n" );
		srand48( arg.seed );

	}

fprintf( stderr, "point 1\n" );

	shape = malloc( Param->ft_end * sizeof( double ) );
fprintf( stderr, "point 4\n" );
	picked = malloc( Param->ft_end * sizeof( int ) );
fprintf( stderr, "point 5\n" );

	for ( i = 0 ; i < Param->ft_end ; i++ ) shape[i] = 0.0, picked[i] = 0 ;
fprintf( stderr, "point 6\n" );

	readShape( in_fp , shape, Param, arg );
fprintf( stderr, "point 7\n" );
	doShape( shape, picked, Param, arg );
fprintf( stderr, "point 8\n" );
	writeShape( picked, Param, arg ); 
fprintf( stderr, "point 9\n" );

	fflush( NULL );
fprintf( stderr, "point 10\n" );
	
}
