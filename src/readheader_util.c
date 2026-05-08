#include "util.h"

#include "args.h"
#include "readheader_util.h"

void	args2param( param_t* p, const arg_t* a ) {

	p->fft_partial = a->fft_partial;
	p->fixX = a->fixX; p->fixY = a->fixY;
	p->fixZ = a->fixZ; p->fixT = a->fixT;

}

void	ppm2pointX( float *fdata, const arg_t* a, param_t* Param ) {
		fprintf( stderr, "ppm2pointX:\n");
		fprintf( stderr, "fixX (ppm) = %le ", a->fixX );
	double	hz_sw = fdata[swstate(fdata,1)];
	double	pnts_sw = Param->X_final;
	double	hz_dwell = hz_sw/pnts_sw;
	double	hz_high = fdata[origstate(fdata,1)] - hz_dwell;
	double	hz_fixX = a->fixX * fdata[obsstate(fdata,1)];
	double	sw_dis = ( hz_fixX - hz_high )/hz_sw;
	double	part1 = 2.0 * pnts_sw * ( 1 - sw_dis );
	double	part2 = pnts_sw/4.0 - part1 + 6.0*pnts_sw/8.0;
	fprintf( stderr, "%le\n", part2);
	while ( part2 >= ( 2.0*pnts_sw ) ) { part2 -= 2.0*pnts_sw; fprintf( stderr,"%le, %le\n", part2, 2.0*pnts_sw ); };
	while ( part2 < ( 0 ) ) { part2 += 2.0*pnts_sw; fprintf( stderr,"%le, %le\n", 2.0*pnts_sw, part2 ); };
//	Param->fixX = ( (long) (part2) % (long)pnts_sw );
//	Param->fixX = ( (long) (part2) % (long)pnts_sw );
	Param->fixX =  part2;
		fprintf( stderr, "hz_sw = %le pnts_sw = %le hz_dwell = %le\n", hz_sw, pnts_sw, hz_dwell );
		fprintf( stderr, "hz_high = %le hz_fixX = %le sw_dis = %le\n", hz_high, hz_fixX, sw_dis );
		fprintf( stderr, "part1 = %le part2 = %le fixX = %le\n", part1, part2, Param->fixX );
}

void	ppm2pointY( float *fdata, const arg_t* a, param_t* Param ) {
		fprintf( stderr, "ppm2pointY:\n");
		fprintf( stderr, "fixY (ppm) = %le ", a->fixY );
	double	hz_sw = fdata[swstate(fdata,2)];
	double	pnts_sw = Param->twoY_final;
	double	hz_dwell = hz_sw/pnts_sw;
	double	hz_high = fdata[origstate(fdata,2)] - hz_dwell;
	double	hz_fixY = a->fixY * fdata[obsstate(fdata,2)];
	double	sw_dis = ( hz_fixY - hz_high )/hz_sw;
	double	part1 = 2.0 * pnts_sw * ( 1 - sw_dis );
	double	part2 = pnts_sw/4.0 - part1 + 6.0*pnts_sw/8.0;
	fprintf( stderr, "%le\n", part2);
	while ( part2 >= ( 2.0*pnts_sw ) ) { part2 -= 2.0*pnts_sw; fprintf( stderr,"%le, %le\n", part2, 2.0*pnts_sw ); };
	while ( part2 < ( 0 ) ) { part2 += 2.0*pnts_sw; fprintf( stderr,"%le, %le\n", 2.0*pnts_sw, part2 ); };
//	Param->fixX = ( (long) (part2) % (long)pnts_sw );
//	Param->fixX = ( (long) (part2) % (long)pnts_sw );
	Param->fixY =  part2;
		fprintf( stderr, "hz_sw = %le pnts_sw = %le hz_dwell = %le\n", hz_sw, pnts_sw, hz_dwell );
		fprintf( stderr, "part1 = %le part2 = %le fixY = %le\n", part1, part2, Param->fixY );
}

void    ppm2pointZ( float *fdata, const arg_t* a, param_t* Param ){
		fprintf( stderr, "ppm2pointZ:\n");
		fprintf( stderr, "fixZ (ppm) = %le ", a->fixZ );
	double	hz_sw = fdata[swstate(fdata,3)];
	double	pnts_sw = Param->twoZ_final;
	double	hz_dwell = hz_sw/pnts_sw;
	double	hz_high = fdata[origstate(fdata,3)] - hz_dwell;
	double	hz_fixZ = a->fixZ * fdata[obsstate(fdata,3)];
	double	sw_dis = ( hz_fixZ - hz_high )/hz_sw;
	double	part1 = pnts_sw * ( 1 - sw_dis );
	double 	part2 = ( pnts_sw - part1 + 1);
	Param->fixZ = ((int) ( part2 + ( pnts_sw /2 ) + 0.5 ) % (int) pnts_sw );
		fprintf( stderr, "hz_sw = %le pnts_sw = %le hz_dwell = %le\n", hz_sw, pnts_sw, hz_dwell );
		fprintf( stderr, "hz_high = %le hz_fixZ = %le sw_dis = %le\n", hz_high, hz_fixZ, sw_dis );
		fprintf( stderr, "part1 = %le part2 = %le fixZ = %le\n", part1, part2, Param->fixZ );
}

void    ppm2pointT( float *fdata, const arg_t* a, param_t* Param ){
		fprintf( stderr, "ppm2pointT:\n");
		fprintf( stderr, "fixT (ppm) = %le ", a->fixT );
	double	hz_sw = fdata[swstate(fdata,4)];
	double	pnts_sw = Param->twoT_final;
	double	hz_dwell = hz_sw/pnts_sw;
	double	hz_high = fdata[origstate(fdata,4)] - hz_dwell;
	double	hz_fixT = a->fixT * fdata[obsstate(fdata,4)];
	double	sw_dis = ( hz_fixT - hz_high )/hz_sw;
	double	part1 = pnts_sw * ( 1 - sw_dis );
	double	part2 = ( pnts_sw - part1 + 1);
	Param->fixT = ( (int) ( part2 + ( pnts_sw /2 ) + 0.5 ) % (int) pnts_sw );
		fprintf( stderr, "hz_sw = %le pnts_sw = %le hz_dwell = %le\n", hz_sw, pnts_sw, hz_dwell );
		fprintf( stderr, "hz_high = %le hz_fixT = %le sw_dis = %le\n", hz_high, hz_fixT, sw_dis );
		fprintf( stderr, "part1 = %le part2 = %le fixT = %le\n", part1, part2, Param->fixT );
}
        int     quadstate( float *fdata, int pos )
        {
                int     ord;
                int     loc;

                switch ( pos ) {
                        case 1 : ord = fdata[FDDIMORDER1]; break;
                        case 2 : ord = fdata[FDDIMORDER2]; break;
                        case 3 : ord = fdata[FDDIMORDER3]; break;
                        case 4 : ord = fdata[FDDIMORDER4]; break;
                        case 5 : ord = fdata[FDDIMORDER5]; break;
                }

                switch ( ord ) {
                        case 1 : loc = FDF1QUADFLAG; break;
                        case 2 : loc = FDF2QUADFLAG; break;
                        case 3 : loc = FDF3QUADFLAG; break;
                        case 4 : loc = FDF4QUADFLAG; break;
                        case 5 : loc = FDF5QUADFLAG; break;
                }


                return( loc );
        }

        int     swstate( float *fdata, int pos )
        {
                int     ord;
                int	loc;

		fprintf( stderr, "pos = %d, dimorder = %f, %f, %f, %f\n", pos, fdata[FDDIMORDER1], fdata[FDDIMORDER2], fdata[FDDIMORDER3], fdata[FDDIMORDER4] );

                switch ( pos ) {
                        case 1 : ord = (int) fdata[FDDIMORDER1]; break;
                        case 2 : ord = (int) fdata[FDDIMORDER2]; break;
                        case 3 : ord = (int) fdata[FDDIMORDER3]; break;
                        case 4 : ord = (int) fdata[FDDIMORDER4]; break;
                        case 5 : ord = (int) fdata[FDDIMORDER5]; break;
			default : fprintf( stderr, "unknown case %d of pos in swstate\n", pos); exit(1);
                }

                switch ( ord ) {
                        case 1 : loc = FDF1SW; break;
                        case 2 : loc = FDF2SW; break;
                        case 3 : loc = FDF3SW; break;
                        case 4 : loc = FDF4SW; break;
                        case 5 : loc = FDF5SW; break;
			default : fprintf( stderr, "unknown case %d of ord in swstate\n", ord); exit(1);
                }

		fprintf( stderr, "ord = %d, loc = %d, FDF?SW = %d, %d, %d, %d\n", ord, loc, FDF1SW, FDF2SW, FDF3SW, FDF4SW );


                return( loc );
        }

        int     origstate( float *fdata, int pos )
        {
                int     ord;
                int     loc;

                switch ( pos ) {
                        case 1 : ord = fdata[FDDIMORDER1]; break;
                        case 2 : ord = fdata[FDDIMORDER2]; break;
                        case 3 : ord = fdata[FDDIMORDER3]; break;
                        case 4 : ord = fdata[FDDIMORDER4]; break;
                        case 5 : ord = (int) fdata[FDDIMORDER5]; break;
                }

                switch ( ord ) {
                        case 1 : loc = FDF1ORIG; break;
                        case 2 : loc = FDF2ORIG; break;
                        case 3 : loc = FDF3ORIG; break;
                        case 4 : loc = FDF4ORIG; break;
                        case 5 : loc = FDF5ORIG; break;
                }


                return( loc );
        }

        int     obsstate( float *fdata, int pos )
        {
                int     ord;
                int     loc;

                switch ( pos ) {
                        case 1 : ord = fdata[FDDIMORDER1]; break;
                        case 2 : ord = fdata[FDDIMORDER2]; break;
                        case 3 : ord = fdata[FDDIMORDER3]; break;
                        case 4 : ord = fdata[FDDIMORDER4]; break;
                        case 5 : ord = (int) fdata[FDDIMORDER5]; break;
                }

                switch ( ord ) {
                        case 1 : loc = FDF1OBS; break;
                        case 2 : loc = FDF2OBS; break;
                        case 3 : loc = FDF3OBS; break;
                        case 4 : loc = FDF4OBS; break;
                        case 5 : loc = FDF5OBS; break;
                }


                return( loc );
        }

        int     ftstate( float *fdata, int pos )
        {
                int     ord;
                int     loc;

                switch ( pos ) {
                        case 1 : ord = fdata[FDDIMORDER1]; break;
                        case 2 : ord = fdata[FDDIMORDER2]; break;
                        case 3 : ord = fdata[FDDIMORDER3]; break;
                        case 4 : ord = fdata[FDDIMORDER4]; break;
                        case 5 : ord = (int) fdata[FDDIMORDER5]; break;
                }

                switch ( ord ) {
                        case 1 : loc = FDF1FTFLAG; break;
                        case 2 : loc = FDF2FTFLAG; break;
                        case 3 : loc = FDF3FTFLAG; break;
                        case 4 : loc = FDF4FTFLAG; break;
                        case 5 : loc = FDF5FTFLAG; break;
                }


                return( loc );
        }

        int     lbl0state( float *fdata, int pos )
        {
                int     ord;
                int     loc;

                switch ( pos ) {
                        case 1 : ord = fdata[FDDIMORDER1]; break;
                        case 2 : ord = fdata[FDDIMORDER2]; break;
                        case 3 : ord = fdata[FDDIMORDER3]; break;
                        case 4 : ord = fdata[FDDIMORDER4]; break;
                        case 5 : ord = (int) fdata[FDDIMORDER5]; break;
                }

                switch ( ord ) {
                        case 1 : loc = FDF1LABEL + 0; break;
                        case 2 : loc = FDF2LABEL + 0; break;
                        case 3 : loc = FDF3LABEL + 0; break;
                        case 4 : loc = FDF4LABEL + 0; break;
                        case 5 : loc = FDF5LABEL + 0; break;
                }


                return( loc );
        }

        int     lbl1state( float *fdata, int pos )
        {
                int     ord;
                int     loc;

                switch ( pos ) {
                        case 1 : ord = fdata[FDDIMORDER1]; break;
                        case 2 : ord = fdata[FDDIMORDER2]; break;
                        case 3 : ord = fdata[FDDIMORDER3]; break;
                        case 4 : ord = fdata[FDDIMORDER4]; break;
                        case 5 : ord = (int) fdata[FDDIMORDER5]; break;
                }

                switch ( ord ) {
                        case 1 : loc = FDF1LABEL + 1; break;
                        case 2 : loc = FDF2LABEL + 1; break;
                        case 3 : loc = FDF3LABEL + 1; break;
                        case 4 : loc = FDF4LABEL + 1; break;
                        case 5 : loc = FDF5LABEL + 1; break;
                }


                return( loc );
        }

        int     apodstate( float *fdata, int pos )
        {
                int     ord;
                int     loc;

                switch ( pos ) {
                        case 1 : ord = fdata[FDDIMORDER1]; break;
                        case 2 : ord = fdata[FDDIMORDER2]; break;
                        case 3 : ord = fdata[FDDIMORDER3]; break;
                        case 4 : ord = fdata[FDDIMORDER4]; break;
                        case 5 : ord = (int) fdata[FDDIMORDER5]; break;
                }

                switch ( ord ) {
                        case 1 : loc = FDF1APOD; break;
                        case 2 : loc = FDF2APOD; break;
                        case 3 : loc = FDF3APOD; break;
                        case 4 : loc = FDF4APOD; break;
                        case 5 : loc = FDF5APOD; break;
                }


                return( loc );
        }

	void	wx_header( float *fdata, FILE *out_xp, int z_size, const arg_t *a ) {
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		{
			header[FDDIMCOUNT] = 3;

			header[FDSIZE] = a->X_final;
			header[apodstate(fdata,1)] = a->X_final;
			header[quadstate(fdata,1)] = FD_COMPLEX;

			header[FDSPECNUM] = fdata[FDF3SIZE];
			header[apodstate(fdata,2)] = fdata[apodstate(fdata,3)];
			header[quadstate(fdata,2)] = fdata[quadstate(fdata,3)];
			header[swstate(fdata,2)] = fdata[swstate(fdata,3)];
			header[obsstate(fdata,2)] = fdata[obsstate(fdata,3)];
			header[origstate(fdata,2)] = fdata[origstate(fdata,3)];
			header[lbl0state(fdata,2)] = fdata[lbl0state(fdata,3)];
			header[lbl1state(fdata,2)] = fdata[lbl1state(fdata,3)];
			header[ftstate(fdata,2)] = fdata[ftstate(fdata,3)];

			header[FDF3SIZE] = z_size;
			header[quadstate(fdata,3)] = FD_REAL;
			header[FDF4SIZE] = 1;
		
			header[FDQUADFLAG] = FD_COMPLEX;

			header[FDTRANSPOSED] = 1;

			fwrite( header, sizeof( float ), 512, out_xp );
		}
	}

	void	wy_header( float *fdata, FILE *out_yp, int z_size, const arg_t *a ) {
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		{
			header[FDDIMCOUNT] = 3;

			header[FDSIZE] = a->Y_final;
			header[apodstate(fdata,1)] = a->Y_final;
			header[quadstate(fdata,1)] = FD_COMPLEX;
			header[swstate(fdata,1)] = fdata[swstate(fdata,2)];
			header[obsstate(fdata,1)] = fdata[obsstate(fdata,2)];
			header[origstate(fdata,1)] = fdata[origstate(fdata,2)];
			header[lbl0state(fdata,1)] = fdata[lbl0state(fdata,2)];
			header[lbl1state(fdata,1)] = fdata[lbl1state(fdata,2)];
			header[ftstate(fdata,1)] = fdata[ftstate(fdata,2)];

			header[FDSPECNUM] = fdata[FDF3SIZE];
			header[apodstate(fdata,2)] = fdata[apodstate(fdata,3)];
			header[quadstate(fdata,2)] = fdata[quadstate(fdata,3)];
			header[swstate(fdata,2)] = fdata[swstate(fdata,3)];
			header[obsstate(fdata,2)] = fdata[obsstate(fdata,3)];
			header[origstate(fdata,2)] = fdata[origstate(fdata,3)];
			header[lbl0state(fdata,2)] = fdata[lbl0state(fdata,3)];
			header[lbl1state(fdata,2)] = fdata[lbl1state(fdata,3)];
			header[ftstate(fdata,2)] = fdata[ftstate(fdata,3)];
		
			header[FDF3SIZE] = z_size;
			header[quadstate(fdata,3)] = FD_REAL;
			header[FDF4SIZE] = 1;

			header[FDQUADFLAG] = FD_COMPLEX;

			header[FDTRANSPOSED] = 1;

			fwrite( header, sizeof( float ), 512, out_yp );
		}
	}

	void	wz_header( float *fdata, FILE *out_zp, int z_size, const arg_t *a )
	{
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		{
			header[FDDIMCOUNT] = 3;
	
			header[FDSIZE] = a->Z_final;
			header[apodstate(fdata,1)] = a->Z_final;
			header[quadstate(fdata,1)] = FD_COMPLEX;
			header[swstate(fdata,1)] = fdata[swstate(fdata,4)];
			header[obsstate(fdata,1)] = fdata[obsstate(fdata,4)];
			header[origstate(fdata,1)] = fdata[origstate(fdata,4)];
			header[lbl0state(fdata,1)] = fdata[lbl0state(fdata,4)];
			header[lbl1state(fdata,1)] = fdata[lbl1state(fdata,4)];
			header[ftstate(fdata,1)] = fdata[ftstate(fdata,4)];

			header[FDSPECNUM] = fdata[FDF3SIZE];
			header[apodstate(fdata,2)] = fdata[apodstate(fdata,3)];
			header[quadstate(fdata,2)] = fdata[quadstate(fdata,3)];
			header[swstate(fdata,2)] = fdata[swstate(fdata,3)];
			header[obsstate(fdata,2)] = fdata[obsstate(fdata,3)];
			header[origstate(fdata,2)] = fdata[origstate(fdata,3)];
			header[lbl0state(fdata,2)] = fdata[lbl0state(fdata,3)];
			header[lbl1state(fdata,2)] = fdata[lbl1state(fdata,3)];
			header[ftstate(fdata,2)] = fdata[ftstate(fdata,3)];
		
			header[FDF3SIZE] = z_size;
			header[quadstate(fdata,3)] = FD_REAL;
			header[FDF4SIZE] = 1;

			header[FDQUADFLAG] = FD_COMPLEX;

			header[FDTRANSPOSED] = 1;

			fwrite( header, sizeof( float ), 512, out_zp );
		}
	}

	void	wt_header( float *fdata, FILE *out_tp, int t_size, const arg_t *a )
	{
		int	i;
		float	header[512];
		for ( i = 0 ; i < 512 ; i++ ) header[i] = fdata[i];

		{
			header[FDDIMCOUNT] = 3;

			header[FDSIZE] = a->T_final;
			header[apodstate(fdata,1)] = a->T_final;
			header[quadstate(fdata,1)] = FD_COMPLEX;
//			header[swstate(fdata,1)] = fdata[swstate(fdata,4)];
//			header[obsstate(fdata,1)] = fdata[obsstate(fdata,4)];
//			header[origstate(fdata,1)] = fdata[origstate(fdata,4)];
//			header[lbl0state(fdata,1)] = fdata[lbl0state(fdata,4)];
//			header[lbl1state(fdata,1)] = fdata[lbl1state(fdata,4)];
//			header[ftstate(fdata,1)] = fdata[ftstate(fdata,4)];

			header[FDSPECNUM] = fdata[FDF3SIZE];
			header[apodstate(fdata,2)] = fdata[apodstate(fdata,3)];
			header[quadstate(fdata,2)] = fdata[quadstate(fdata,3)];
			header[swstate(fdata,2)] = fdata[swstate(fdata,3)];
			header[obsstate(fdata,2)] = fdata[obsstate(fdata,3)];
			header[origstate(fdata,2)] = fdata[origstate(fdata,3)];
			header[lbl0state(fdata,2)] = fdata[lbl0state(fdata,3)];
			header[lbl1state(fdata,2)] = fdata[lbl1state(fdata,3)];
			header[ftstate(fdata,2)] = fdata[ftstate(fdata,3)];
		
			header[FDF3SIZE] = t_size;
			header[quadstate(fdata,3)] = FD_REAL;
			header[FDF4SIZE] = 1;

			header[FDQUADFLAG] = FD_COMPLEX;

			header[FDTRANSPOSED] = 1;

			fwrite( header, sizeof( float ), 512, out_tp );
		}
	}

void	readBprocs( bruker_t *Bruker, bruker_action_t action ) 
{
	FILE	*procs = NULL;
	FILE	*new_procs = NULL;
	char	line[1024];
	int	len = 1024;
	int	read, write;
	char	dummy[1024];

	if ( (procs = fopen( "./procs", "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", "./procs" ); exit( 1 );
	}

	if ( action == BRUKER_WRITEALSO ) {
		if ( ( new_procs = fopen( "./.new_procs", "w")) == NULL ) {
			fprintf( stderr, "Cannot open file %s!\n", "./.new_procs" ); exit( 1 );
		}
	}

	while (( read = get_line( line, len, procs )) != -1 ) {

		if ( action == BRUKER_READONLY && !strncmp( line, "##", 2 ) ){
			if ( read >= 10 && !strncmp( &(line[2]), "$FT_mod=", 8 ) ) sscanf( line, "%s %d", dummy, &(Bruker->D_FTmod) );
			if ( read >=  6 && !strncmp( &(line[2]), "$SI=", 4 ) )     sscanf( line, "%s %d", dummy, &(Bruker->D_final) );
			if ( read >=  8 && !strncmp( &(line[2]), "$XDIM=", 6 ) )   sscanf( line, "%s %d", dummy, &(Bruker->D_xdim) );
			if ( read >=  6 && !strncmp( &(line[2]), "END=", 4 ) )  break;
		}
		if ( action == BRUKER_WRITEALSO && !strncmp( line, "##", 2 ) ){

			if ( read >=  6 && !strncmp( &(line[2]), "$SI=", 4 ) )     sprintf( line, "##$SI= %d", Bruker->D_final );
			if ( read >=  8 && !strncmp( &(line[2]), "$XDIM=", 6 ) )   sscanf( line, "%s %d", dummy, &(Bruker->D_xdim) );
		}
		if ( action == BRUKER_WRITEALSO ) write = put_line( line, len, new_procs );

		if ( !strcmp( line, "##END=" ) )break;
	}

	if ( procs ) fclose( procs );
	if ( new_procs ) fclose( new_procs );

	if ( action == BRUKER_WRITEALSO ) system("mv -f ./procs ./.old_procs");
	if ( action == BRUKER_WRITEALSO ) system("mv -f ./.new_procs ./procs");
	
	return;
}

void	readBproc2s( bruker_t *Bruker, bruker_action_t action ) 
{
	FILE	*proc2s = NULL;
	FILE	*new_proc2s = NULL;
	char	line[1024];
	int	len = 1024;
	int	read, write;
	char	dummy[1024];

	if ( (proc2s = fopen( "./proc2s", "r")) == NULL ) {
		fprintf( stderr, "Cannot find file %s!\n", "./proc2s" ); exit( 1 );
	}

	if ( action == BRUKER_WRITEALSO ) if ( ( new_proc2s = fopen( "./.new_proc2s", "w")) == NULL ) {
		fprintf( stderr, "Cannot open file %s!\n", "./.new_proc2s" ); exit( 1 );
	}

	while (( read = get_line( line, len, proc2s )) != -1 ) {

		if ( action == BRUKER_READONLY && !strncmp( line, "##", 2 ) ){
			if ( read >= 10 && !strncmp( &(line[2]), "$FT_mod=", 8 ) ) sscanf( line, "%s %d", dummy, &(Bruker->X_FTmod) );
			if ( read >=  6 && !strncmp( &(line[2]), "$SI=", 4 ) )     sscanf( line, "%s %d", dummy, &(Bruker->X_final) );
			if ( read >=  8 && !strncmp( &(line[2]), "$XDIM=", 6 ) )   sscanf( line, "%s %d", dummy, &(Bruker->X_xdim) );
			if ( read >=  6 && !strncmp( &(line[2]), "END=", 4 ) )  break;
		}
		if ( action == BRUKER_WRITEALSO && !strncmp( line, "##", 2 ) ){
			if ( read >=  6 && !strncmp( &(line[2]), "$SI=", 4 ) )     sprintf( line, "##$SI= %d", Bruker->X_final );
			if ( read >=  8 && !strncmp( &(line[2]), "$XDIM=", 6 ) )   sscanf( line, "%s %d", dummy, &(Bruker->X_xdim) );
		}
		if ( action == BRUKER_WRITEALSO )  write = put_line( line, len, new_proc2s );

		if ( !strcmp( line, "##END=" ) )break;
	}

	if ( proc2s ) fclose( proc2s );
	if ( new_proc2s ) fclose( new_proc2s );


	if ( action == BRUKER_WRITEALSO ) system("mv -f ./proc2s ./.old_proc2s");
	if ( action == BRUKER_WRITEALSO ) system("mv -f ./.new_proc2s ./proc2s");
	
	return;
}

void	read_brr2pipe_1D_header( float *fdata, bruker_t *Bruker, param_t *Param, FILE *out_fp, const arg_t *a )
{

	fdatafill_2D_header(fdata);

	readBprocs( Bruker, BRUKER_READONLY );
	readBproc2s( Bruker, BRUKER_READONLY );

	if (a->X_final ) Param->X_final = fdata[FDSIZE] = a->X_final;
	else		 Param->X_final = fdata[FDSIZE] = Bruker->X_final/2;

	fdata[FDSPECNUM] = Bruker->D_final;

	fwrite( fdata, sizeof( float ), 512, out_fp );
}

void	read_pipe2brr_1D_header( float *fdata, bruker_t *Bruker, param_t *Param, FILE *out_fp, const arg_t *a )
{
	int	no_phase = 0;

	Bruker->D_final = fdata[FDSPECNUM];
	Bruker->X_final = 2*fdata[FDSIZE];
	Param->X_final = fdata[FDSIZE];

	readBprocs( Bruker, BRUKER_WRITEALSO );
	readBproc2s( Bruker, BRUKER_WRITEALSO );

	fflush( NULL );
}
