# markoffgraph-lab — Đồ thị Markoff modulo số nguyên tố

Lab kiểm chứng bằng liệt kê toàn bộ (số học nguyên chính xác, thư viện
chuẩn Python thuần) giả thuyết Baragar về đồ thị Markoff modulo số
nguyên tố, và đo cấu trúc xung quanh: số nghiệm dạng đóng, bậc đỉnh,
nghiệm có tọa độ 0, đường kính, thương hoán vị, quỹ đạo quay, và chỗ
gãy khi modulus là hợp số.

## Nguồn và phạm vi — đọc kỹ trước khi dùng

- Lab này chỉ dựa trên **abstract** của arXiv:2612.36937 (Enrico
  Jabara, "Connectivity of Markoff graphs modulo primes", nộp
  22/12/2026): với mọi số nguyên tố `p ≥ 5`, mọi nghiệm khác không
  của `x² + y² + z² = xyz` trên `F_p` đều tới được từ `(3,3,3)` bằng
  ba phép đối hợp Vieta `(x,y,z) ↦ (yz−x, y, z)`, `(x, xz−y, z)`,
  `(x, y, xy−z)`. Abstract tách hai khoảng: `p ≥ 3·10⁶⁷` dùng
  Wronskian trên đường cong hữu tỉ + phủ ước phân số + cận Fourier;
  `5 ≤ p ≤ 10⁶⁸` dùng hạn chế đồng dư từ tổng quỹ đạo, hạng chính xác
  cho 44 số nguyên tố phụ, sàng CRT và tìm kiếm trực tiếp trên đồ thị
  nhỏ.
- Lab **không** tái lập chứng minh đó và không đọc toàn văn. Lab kiểm
  chứng khẳng định bằng liệt kê toàn bộ tới `p = 997` (997.000 đỉnh)
  và quét mọi số nguyên tố `5..499`.
- "Nghiệm khác không" trong lab nghĩa là bộ ba khác `(0,0,0)`. Cách
  hiểu chặt hơn "mọi tọa độ khác 0" được theo dõi riêng vì nó hành xử
  khác hẳn (mục 3 dưới đây) — abstract không khẳng định cách hiểu
  chặt, và lab không gán nó cho tác giả.
- Phép quay `R(x,y,z) = (y, z, yz−x)` (đối hợp Vieta thứ nhất rồi hoán
  vị vòng) là định nghĩa của lab, chọn vì bảo toàn tập nghiệm;
  abstract nhắc "rotation orbits" mà không định nghĩa trong abstract.
- Các công thức dạng đóng dưới đây do lab khớp từ census và kiểm
  chứng bằng liệt kê trong khoảng ghi rõ; lab không khẳng định chứng
  minh cho chúng.

## Phát hiện chính (số liệu từ `benchmarks/bench.py`, 8 bảng)

### 1. Baragar đúng ở mọi nơi đã kiểm, và số nghiệm có dạng đóng theo p mod 4

BFS từ `(3,3,3)` chạm **toàn bộ** nghiệm khác không cho mọi số nguyên
tố `5..499` (93 số nguyên tố, 0 thất bại) và tại `p = 997` chạm đủ
997.000/997.000 đỉnh, đỉnh xa nhất cách 23 bước, khoảng cách trung
bình 18,052 (so `log₂(997000) ≈ 19,93` — đồ thị gần như cây nhị phân
phân nhánh). `(0,0,0)` là đỉnh cô lập duy nhất bị loại: cả ba phép
Vieta đều cố định nó.

Tổng số nghiệm (kể cả `(0,0,0)`) khớp đúng công thức theo `p mod 4`
ở mọi số nguyên tố đã quét tới 997:

- `p ≡ 1 (mod 4)`: `p² + 3p + 1` (p=5: 41; p=13: 209; p=101: 10.505;
  p=997: 997.001);
- `p ≡ 3 (mod 4)`: `p² − 3p + 1` (p=7: 29; p=11: 89; p=499: 247.505);

tức `p² + 3χ(−1)p + 1`. Biên: `p=2` có 5 nghiệm, `p=3` chỉ có
`(0,0,0)` — khoảng `p ≥ 5` của abstract là cần thiết ở đầu dưới.

### 2. Bậc đỉnh: gần như 3-regular, đỉnh bậc 2 đếm được dạng đóng

Đỉnh bị một phép đối hợp Vieta cố định có bậc 2 thay vì 3. Số đỉnh
như vậy khớp đúng `3(p − 4 − χ(−1))` cho mọi số nguyên tố `5..199`:
p=5 có 0 đỉnh (đồ thị 3-regular hoàn hảo, 40 đỉnh), p=7 có 12/28,
p=13 có 24/208, p=101 có 288/10.504, p=199 có 588/38.404. Không đỉnh
nào bị hai phép đối hợp cùng cố định trong khoảng đã quét. Kiểm chứng
độc lập: đỉnh cố định bởi đối hợp x thỏa `2x = yz`, thế vào phương
trình cho `(y²−4)(z²−4) = 16`; oracle liệt kê phương trình đã phân
tích này cho đúng 1/3 tổng số trên (đối xứng ba tọa độ).

### 3. Hai cách hiểu "khác không" tách nhau đúng tại p = 5

Nghiệm có đúng một tọa độ 0: `x=0` ép `y²+z²=0`, chỉ có nghiệm khác
không khi `χ(−1)=+1`. Census: đúng `6(p−1)` nghiệm một-tọa-độ-0 khi
`p ≡ 1 (mod 4)` (p=13: 72; p=101: 600), đúng 0 khi `p ≡ 3 (mod 4)`;
hai tọa độ 0 ép tọa độ thứ ba bằng 0. Hệ quả đếm được: nghiệm mọi
tọa độ khác 0 có đúng `p²−3p+6` khi `p ≡ 1 (mod 4)` (p=13: 136;
p=101: 9.904) và đúng `p²−3p` khi `p ≡ 3 (mod 4)` — hai lớp đồng dư
chỉ lệch nhau 6 ở phần không-tọa-độ-0, toàn bộ số hạng `3χ(−1)p`
trong công thức mục 1 nằm ở nghiệm có tọa độ 0.

Đồ thị cảm sinh trên nghiệm **mọi tọa độ khác 0** thì: tại `p=5` vỡ
thành 4 thành phần cỡ 4 (16 đỉnh), nhưng liên thông cho mọi
`7 ≤ p ≤ 300` đã quét — kể cả `p ≡ 1 (mod 4)` nơi việc xóa 72–600
đỉnh tọa độ-0 vẫn không cắt được đồ thị. Tức cách hiểu chặt chỉ sai
ở đúng số nguyên tố nhỏ nhất trong khoảng của định lý.

### 4. Đường kính không đơn điệu theo p; (3,3,3) thường không phải tâm

All-pairs BFS cho `p ≤ 47`: bán kính/đường kính là (5,6) tại p=5,
(6,6) tại p=7 và (10,10) tại p=11 (mọi đỉnh đều là tâm), nhưng
(12,16) tại p=29 và (13,17) tại p=41, trong khi p=31 chỉ (11,14) và
p=47 chỉ (13,14) dù nhiều đỉnh hơn p=41. Độ lệch tâm của `(3,3,3)`
cũng nhảy: 15 tại p=29 nhưng 11 tại p=31, 16 tại p=101. `(3,3,3)` là
tâm tại p=5, 17, 19, 23, 31 nhưng không phải tâm tại p=13 (ecc 11 so
bán kính 10), 29 (15 so 12), 37, 41, 43, 47. Số đỉnh tâm dao động
mạnh: 4 tại p=17/19/31, 924 tại p=43.

### 5. Thương S₃ và lật dấu: cấu trúc orbit sạch

Thương theo hoán vị tọa độ: lớp orbit cỡ 1 duy nhất là `(3,3,3)`;
lớp orbit cỡ 3 (đúng hai tọa độ bằng nhau) đúng `p−2` lớp ở mọi p đã
kiểm (p=101: 99 lớp, 1.701 lớp cỡ 6, tổng 1.801 lớp); BFS trên đồ thị
thương chạm mọi lớp với khoảng cách tối đa bằng đúng ecc của
`(3,3,3)` trong đồ thị gốc ở các p đã kiểm (5, 6, 11, 15, 16). Lật
dấu đúng hai tọa độ (nhóm Klein bốn) chia tập đỉnh thành các orbit
**toàn bộ cỡ 4**, không ngoại lệ, kể cả khi có tọa độ 0 — nên số đỉnh
luôn chia hết cho 4.

### 6. Quỹ đạo quay ít và dài; vỏ BFS là cây hoàn hảo tới khi va chạm

Phép quay `R` có rất ít quỹ đạo so với số đỉnh: 2 quỹ đạo tại p=5
(dài nhất 30/40 đỉnh), 6 tại p=13 (dài nhất 78/208), 56 tại p=101
(dài nhất 1.248/10.504), 582 tại p=997 (dài nhất 18.582/997.000,
trung bình 1.713). Vỏ BFS quanh `(3,3,3)` trùng đúng cây 3-regular
`3·2^(k−1)` cho tới vỏ đầu tiên va chạm: k=3 tại p=7/11, k=4 tại
p=29/101 (18 và 21 so 24), k=8 tại p=499 (369 so 384), k=10 tại
p=997 (1.527 so 1.536) — va chạm đầu tiên chỉ thiếu 9 đỉnh so cây.
Vỏ đầy đủ tại p=997 tăng gấp đôi gần hoàn hảo tới k=16 rồi sụp nhanh:
`[..., 82701, 143115, 214947, 247185, 169284, 45342, 2451, 21]`.

### 7. Hợp số: liên thông gãy theo hai cơ chế khác nhau

- **Lũy thừa nguyên tố gãy nặng**: mod 4 có 11 thành phần, mod 8 có
  14, mod 9 có 7, mod 25 có 27 (thành phần lớn nhất 1.000/1.124),
  mod 27 có 10. Mod 4 và mod 8 còn có đúng 7 đỉnh cô lập: các bộ ba
  khác không với tọa độ trong `{0, n/2}`, bị mọi phép Vieta cố định.
- **Không chính phương ghép nối qua CRT**: số nghiệm nhân đúng theo
  CRT (`|S(ab)| = |S(a)|·|S(b)|` khi nguyên tố cùng nhau, kiểm chứng
  (2,5), (3,5), (5,7), (3,7)), nhưng phép Vieta tác động đồng thời lên
  cả hai thành phần nên đồ thị không giữ liên thông: mod 10 vỡ thành
  [160, 40, 4], mod 35 thành [1120, 40, 28]. Ba ngoại lệ liên thông
  mod 6, 15, 21 đều chứa thừa số 3 — mà mod 3 chỉ có nghiệm `(0,0,0)`
  nên CRT để nguyên đồ thị của thừa số nguyên tố còn lại.

## Cách chạy

```bash
python3 -m unittest discover -s tests   # 31 test
python3 -m benchmarks.bench             # 8 bảng, ~71 giây
```

Liệt kê nhanh `solutions_fast` dùng biệt thức
`D = (xy)² − 4(x²+y²)` và bảng căn bậc hai modulo p, O(p²); oracle
`solutions_bruteforce` O(n³) đối chiếu cho p nhỏ và dùng cho hợp số.

## English summary

Exact-enumeration lab for Baragar's conjecture on Markoff graphs
modulo primes (abstract of arXiv:2612.36937 only; the proof itself is
not reproduced). BFS from (3,3,3) reaches every nonzero solution of
x²+y²+z²=xyz over F_p for all primes 5..499 and at p=997 (997,000
vertices, eccentricity 23). Solution counts fit p²+3χ(−1)p+1 exactly;
degree-2 vertices (fixed by one Vieta involution) number exactly
3(p−4−χ(−1)); the stricter all-coordinates-nonzero induced subgraph
fails only at p=5 (four 4-vertex components) and is connected for
7≤p≤300; diameter is non-monotone in p and (3,3,3) is often not a
center; S₃-quotient orbit sizes are 1, p−2 classes of size 3, rest
size 6; sign-flip orbits are all size 4; rotation orbits are few and
long; BFS shells match the 3-regular tree until a first collision
shell (k=10 at p=997, 1527 vs 1536); composite moduli disconnect via
prime-power splitting (7 isolated vertices mod 4 and mod 8) and CRT
coupling (mod 10 → [160,40,4], mod 35 → [1120,40,28]), with 6/15/21
connected only because mod 3 has a single solution.

## Giấy phép

MIT — xem `LICENSE`.
