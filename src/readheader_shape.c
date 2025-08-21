#include "util.h"

#include "args.h"
#include "readheader_util.h"
#include "readheader_shape.h"


void	read_shape_header( float *fdata,  param_t *p, arg_t *a ) {

	switch ( a->dim ) {
		case 1: 
			if ( fdata[quadstate(fdata,1)] != FD_REAL ) {
				fprintf( stderr, " the x dimension have to be real\n" );
				exit( 2 );
			} break;
		case 2: 
			if ( fdata[quadstate(fdata,1)] != FD_REAL || fdata[quadstate(fdata,2)] != FD_REAL ) {
				fprintf( stderr, " the x and y imensions have to be real\n" );
				exit( 2 );
			} break;
		case 3: 
			if ( fdata[quadstate(fdata,1)] != FD_REAL || fdata[quadstate(fdata,2)] != FD_REAL || fdata[quadstate(fdata,3)] != FD_REAL ) {
				fprintf( stderr, " the x, y and z dimension have to be real\n" );
				exit( 2 );
			} break;
		case 4: 
			if ( fdata[quadstate(fdata,1)] != FD_REAL || fdata[quadstate(fdata,2)] != FD_REAL || fdata[quadstate(fdata,3)] != FD_REAL || fdata[quadstate(fdata,4)] != FD_REAL ) {
				fprintf( stderr, " the x, y, z and t dimension have to be real\n" );
				exit( 2 );
			} break;
		defaul: {
				exit( 2 );
			} break;
	} 

	a->X_final = p->X_init = fdata[FDSIZE];
	a->Y_final = p->Y_init = fdata[FDSPECNUM];
	a->Z_final = p->Z_init = fdata[FDF3SIZE];
	a->T_final = p->T_init = fdata[FDF4SIZE];

}

