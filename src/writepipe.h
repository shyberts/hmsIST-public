#ifndef	 _writepipe_H
#define	 _writepipe_H	1

void     writePipe( FILE *out_fp, void* data_out, param_t* Param, arg_t arg );

void     writeProjPipe( char dir, FILE *out_fp, void* data_out, int  N_iter, param_t* Param, arg_t arg );
#endif	 /* _writepipe_H */
