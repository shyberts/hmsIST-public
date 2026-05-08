#ifndef	 _readheader_util_H
#define	 _readheader_util_H	1

#include "bruker.h"
#include "fdatafill.h"

void	args2param( param_t* p, const arg_t* a);
void	ppm2pointX( float *fdata, const arg_t* a, param_t* Param );
void	ppm2pointY( float *fdata, const arg_t* a, param_t* Param );
void	ppm2pointZ( float *fdata, const arg_t* a, param_t* Param );
void	ppm2pointT( float *fdata, const arg_t* a, param_t* Param );

int     quadstate( float *fdata, int pos );
int     swstate( float *fdata, int pos );
int     origstate( float *fdata, int pos );
int     obsstate( float *fdata, int pos );
int     ftstate( float *fdata, int pos );
int     lbl0state( float *fdata, int pos );
int     lbl1state( float *fdata, int pos );
int     apodstate( float *fdata, int pos );

void	wx_header( float *fdata, FILE *out_xp, int z_size, const arg_t *a );
void	wy_header( float *fdata, FILE *out_yp, int z_size, const arg_t *a );
void	wz_header( float *fdata, FILE *out_zp, int z_size, const arg_t *a );
void	wt_header( float *fdata, FILE *out_tp, int z_size, const arg_t *a );

void	readBprocs( bruker_t *Bruker, bruker_action_t action ) ;
void	readBproc2s( bruker_t *Bruker, bruker_action_t action ) ;
void	read_brr2pipe_1D_header( float *fdata, bruker_t *Bruker, param_t *Param, FILE *out_fp, const arg_t *a );
void	read_pipe2brr_1D_header( float *fdata, bruker_t *Bruker, param_t *Param, FILE *out_fp, const arg_t *a );
#endif	 /* _readheader_util_H */
