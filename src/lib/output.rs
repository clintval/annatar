use nalgebra_sparse::CsrMatrix;

pub const X_ENCODING: &str = "alternate allele fraction, AD_alt / (AD_ref + AD_alt) from the \
    same row of the layers; stored, zeros included, where that sum is above zero and neither count \
    is missing; layers['GT'] holds the copies of this ALT in the called genotype";

pub enum LayerMatrix {
    I8(CsrMatrix<i8>),
    I32(CsrMatrix<i32>),
    F32(CsrMatrix<f32>),
}

pub enum UnsValue {
    Text(String),
    List(Vec<String>),
}

pub enum Column {
    Int(Vec<i64>),
    NullableInt(Vec<Option<i64>>),
    Float(Vec<f64>),
    Flag(Vec<bool>),
    NullableFlag(Vec<Option<bool>>),
    Text(Vec<Option<String>>),
}

pub struct Output {
    pub obs_names: Vec<String>,
    pub obs: Vec<(String, Column)>,
    pub var_names: Vec<String>,
    pub var: Vec<(String, Column)>,
    pub x: CsrMatrix<f32>,
    pub layers: Vec<(String, LayerMatrix)>,
    pub uns: Vec<(String, UnsValue)>,
}
