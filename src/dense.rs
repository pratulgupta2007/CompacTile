use crate::index::{prelude::*,MappedOrientation};
use kmers::naive_impl::CanonicalKmer;
use std::{ffi::{c_void,c_char,CStr},slice};
#[no_mangle]
pub unsafe extern "C" fn dense_open(path:*const c_char)->*mut DenseIndex{
 Box::into_raw(Box::new(DenseIndex::deserialize_from_cpp(CStr::from_ptr(path).to_str().unwrap()).unwrap()))
}
#[no_mangle]
pub unsafe extern "C" fn dense_close(pi:*mut DenseIndex){drop(Box::from_raw(pi));}
#[no_mangle]
pub unsafe extern "C" fn dense_emit(pi:*const DenseIndex,word:*const u8,ctx:*mut c_void,emit:extern "C" fn(*mut c_void,usize,usize,bool)){
 let k=CanonicalKmer::from(std::str::from_utf8(slice::from_raw_parts(word,15)).unwrap());
 if let Some(h)=(&*pi).get_ref_pos(&k){for i in 0..h.len(){let x=h.decode_hit(i);emit(ctx,x.ref_id,x.pos,x.orientation==MappedOrientation::Backward);}}
}
