# Lý thuyết tách pha và phần mở rộng

TV5: Tiến Trần (Alan). Mã nguồn: extensions/ và viz/. Trạng thái: đã viết bản nháp đầy đủ, có kết quả trên mesh thật; có thêm ILP + LKH và mật độ ứng viên của pipeline chung; chờ TV5 kiểm tra lại.

## Bài toán gộp và TSPN

### Định nghĩa

Phần này dùng ký hiệu của phần set cover (TV2): V là tập m viewpoint ứng viên, F là tập n tam giác của mesh, a_f > 0 là diện tích tam giác f, Vis(v) ⊆ F là tập tam giác mà viewpoint v nhìn thấy, Cov(S) = ∪_{v ∈ S} Vis(v), c(S) = Σ_{f ∈ Cov(S)} a_f, và A_cov = c(V) là diện tích có ít nhất một ứng viên nhìn thấy. Thêm vào đó, D(u, v) là khoảng cách bay giữa hai ứng viên do `routing/` tính; sau metric closure, D đối xứng, có đường chéo bằng 0 và thỏa bất đẳng thức tam giác.

Bài toán gộp chọn tập viewpoint và thứ tự bay trong cùng một bước.

* Input: F, a, V, Vis, D và ngưỡng coverage τ ∈ (0; 1].
* Output: tập S ⊆ V có k phần tử và một thứ tự vòng π = (π_1, ..., π_k) của S.
* Mục tiêu: tối thiểu độ dài tour khép kín L(π) = Σ_{i=1..k} D(π_i, π_{i+1}), với π_{k+1} = π_1.
* Ràng buộc: c(S) ≥ τ · A_cov.

Hàm mục tiêu trong mã nguồn đúng là độ dài tour này (`tour_length` trong `extensions/tour.py`). Số viewpoint, thời gian chụp và thời gian quay camera không có mặt trong mục tiêu. Các hàm trong `extensions/` nhận τ tính trên tổng diện tích mesh, còn `setcover/` tính τ trên A_cov, nên script thực nghiệm nhân τ với tỷ lệ A_cov / Σ_{f ∈ F} a_f trước khi gọi để mọi phương pháp có cùng ràng buộc.

Pipeline hai pha giải một bài toán khác. Pha 1 tìm tập S nhỏ nhất thỏa ràng buộc phủ mà không dùng tới D. Pha 2 tìm tour ngắn nhất trên tập đó và không còn quyền thay đổi S. Gọi TSP(S) là độ dài tour tối ưu qua S và k* là kích thước nhỏ nhất của một tập thỏa ràng buộc phủ. Khi đó:

OPT = min { TSP(S) : c(S) ≥ τ · A_cov }

L_2p = min { TSP(S) : c(S) ≥ τ · A_cov, |S| = k* } ≥ OPT

L_2p là kết quả thuận lợi nhất mà một pipeline dùng cover nhỏ nhất có thể đạt được, vì đã lấy cover nhỏ nhất có tour ngắn nhất và giải TSP tối ưu. Hiệu L_2p − OPT vì vậy là sai số do chính việc tách pha, không phải do heuristic.

### Độ khó

Mệnh đề 1. Bài toán gộp là NP-khó; metric TSP và set cover đều là trường hợp riêng của nó.

Quy dẫn từ metric TSP. Cho m thành phố với khoảng cách metric D. Tạo m viewpoint và m tam giác diện tích 1, mỗi tam giác chỉ được đúng một viewpoint riêng nhìn thấy, và đặt τ = 100%. Tập khả thi duy nhất là S = V, nên lời giải tối ưu của bài toán gộp là tour TSP tối ưu. Kết quả vẫn đúng với khoảng cách Euclid, vì TSP Euclid trong mặt phẳng đã NP-khó (Papadimitriou, 1977).

Quy dẫn từ set cover. Mỗi phần tử của tập nền là một tam giác diện tích 1, mỗi tập con là một viewpoint, τ = 100% và D(u, v) = 1 với mọi u ≠ v. D là metric vì 1 ≤ 1 + 1. Tour khép kín qua k ≥ 2 viewpoint dài đúng k; trường hợp một tập con đã phủ hết (tour dài 0) được kiểm tra riêng trong thời gian đa thức. Do đó tối thiểu độ dài tour trùng với tối thiểu |S|.

Quy dẫn thứ hai giữ nguyên giá trị mục tiêu nên chuyển luôn ngưỡng không xấp xỉ được của set cover: xấp xỉ bài toán gộp trong tỷ lệ (1 − ε) ln n với mọi ε > 0 là NP-khó khi D là metric tổng quát (Dinur và Steurer, 2014). Kết luận này không áp dụng trực tiếp cho D Euclid, vì không thể đặt quá bốn điểm cách đều nhau trong không gian ba chiều. Khi D hữu tỷ, bản quyết định thuộc NP với chứng chỉ (S, π). Cả hai quy dẫn được kiểm tra bằng máy trên 20 instance ngẫu nhiên có 7 viewpoint: `exact_small` khớp với vét cạn TSP ở quy dẫn thứ nhất và khớp với kích thước cover nhỏ nhất ở quy dẫn thứ hai.

### Liên hệ với TSP with neighborhoods

TSP with neighborhoods (TSPN) cho một họ miền và tìm tour ngắn nhất chạm vào mọi miền. Arkin và Hassin (1994) đưa ra các thuật toán xấp xỉ cho bài toán này với một số lớp miền hình học. Trong bài toán kiểm tra công trình, neighborhood N_f của tam giác f là miền gồm các vị trí mà từ đó một hướng camera nào đó nhìn thấy f. Nếu τ = 100%, vị trí được chọn liên tục và hướng camera tự do, bài toán gộp trở thành TSPN với họ miền {N_f}.

Phiên bản rời rạc của nhóm thay N_f bằng nhóm hữu hạn G_f = {v ∈ V : f ∈ Vis(v)}. Với τ = 100%, tour phải đi qua ít nhất một phần tử của mỗi G_f (với f ∈ Cov(V)), tức là một generalized TSP, còn gọi là group TSP, có các nhóm chồng lên nhau. Bài toán của nhóm khác TSPN kinh điển ở bốn điểm. Thứ nhất, các nhóm chồng lấn mạnh vì một viewpoint thấy nhiều tam giác, và chính sự chồng lấn này đưa set cover vào bài toán. Thứ hai, N_f nằm trong không gian ba chiều, thường không lồi và có thể không liên thông do che khuất, trong khi các tỷ lệ xấp xỉ hằng số đã biết dành cho lớp miền đặc biệt trong mặt phẳng, chẳng hạn miền liên thông có đường kính tương đương (Dumitrescu và Mitchell, 2003). Thứ ba, khi τ < 100%, tour được phép bỏ qua một số nhóm miễn là đủ diện tích. Thứ tư, chất lượng lời giải bị giới hạn bởi tập ứng viên đã lấy mẫu. Safra và Schwartz (2006) chứng minh rằng group TSP trong mặt phẳng Euclid không xấp xỉ được với bất kỳ tỷ lệ hằng số nào trừ khi P = NP, nên không nên kỳ vọng một tỷ lệ hằng số cho bài toán gộp tổng quát.

Một bài toán gần khác là covering salesman problem (Current và Schilling, 1989), trong đó mỗi thành phố nằm ngoài tour phải ở trong một khoảng cách cho trước tới một thành phố trên tour. Bài toán gộp thay tiêu chí khoảng cách đó bằng quan hệ nhìn thấy.

## Phản ví dụ cho cách tách hai pha

### Instance góc tường

Instance được cài trong `extensions/counterexample.py`, hàm `corner_instance(L, eps, w)`. Một góc nhà có hai bức tường vuông góc: W1 thuộc mặt phẳng y = 0 và W2 thuộc mặt phẳng x = 0. Mỗi tường rộng w = 3 m, cao 3 m và chia thành ba dải ngang cao 1 m; mỗi dải gồm hai tam giác diện tích 1,5 m², tổng cộng 12 tam giác. Có năm viewpoint ứng viên. A và C đứng xa, mỗi viewpoint nhìn trọn một tường, và cách nhau đúng L. Ba viewpoint B1, B2, B3 đứng sát góc nhà, cách nhau ε theo chiều cao, mỗi viewpoint chụp một dải của cả hai tường.

Bảng 1. Tọa độ (m, làm tròn 3 chữ số) và quan hệ nhìn thấy của instance góc tường với L = 10 m, ε = 0,1 m. Số 1 nghĩa là thấy cả hai tam giác của dải.

| Viewpoint | (x; y; z) | W1 dải 1 | W1 dải 2 | W1 dải 3 | W2 dải 1 | W2 dải 2 | W2 dải 3 |
| :---- | :---- | :--: | :--: | :--: | :--: | :--: | :--: |
| A | (−1,5; 5,571; 1,5) | 1 | 1 | 1 | 0 | 0 | 0 |
| C | (5,571; −1,5; 1,5) | 0 | 0 | 0 | 1 | 1 | 1 |
| B1 | (1; 1; 1,4) | 1 | 0 | 0 | 1 | 0 | 0 |
| B2 | (1; 1; 1,5) | 0 | 1 | 0 | 0 | 1 | 0 |
| B3 | (1; 1; 1,6) | 0 | 0 | 1 | 0 | 0 | 1 |

### Chứng minh

Định lý 1. Với τ = 100% và 2ε < L, cover nhỏ nhất của instance là duy nhất và bằng {A, C}, trong khi lời giải gộp tối ưu là {B1, B2, B3}. Tỷ số L_2p / OPT = L / (2ε) không bị chặn.

Chứng minh. Không viewpoint nào thấy đủ 12 tam giác nên k* ≥ 2, và {A, C} phủ hết nên k* = 2. Các cặp khác đều hụt: {A, B_i} bỏ sót hai dải của W2, {C, B_i} bỏ sót hai dải của W1, còn {B_i, B_j} bỏ sót dải thứ ba trên cả hai tường. Pha 1 giải tối ưu vì vậy bắt buộc trả về {A, C}, và tour khép kín qua hai điểm này dài 2L.

Xét một tập khả thi S bất kỳ. Nếu S chứa cả A và C thì TSP(S) ≥ 2L theo bất đẳng thức tam giác. Nếu S thiếu A, ba dải của W1 chỉ còn được thấy lần lượt bởi B1, B2, B3, nên S phải chứa cả ba; trường hợp thiếu C đối xứng. Tour qua ba điểm thẳng hàng B1, B2, B3 dài ε + ε + 2ε = 4ε, và thêm viewpoint không làm tour ngắn đi trong metric. Vậy OPT = min(2L, 4ε) = 4ε khi 2ε < L, và tỷ số bằng 2L / (4ε) = L / (2ε). Giữ L cố định và cho ε tiến tới 0, tỷ số tiến tới vô cùng.

Để tỷ số tăng, ta thu nhỏ ε chứ không cần tăng L, nên phản ví dụ không đòi hỏi camera có tầm nhìn vô hạn. Vét cạn mọi tập con và mọi hoán vị, độc lập với quy hoạch động trong `exact_small`, cho kết quả khớp công thức.

Bảng 2. Vét cạn trên instance góc tường với L = 10 m.

| ε (m) | Tour hai pha (m) | Tour gộp (m) | Tỷ số | L / (2ε) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 20 | 4 | 5 | 5 |
| 0,5 | 20 | 2 | 10 | 10 |
| 0,1 | 20 | 0,4 | 50 | 50 |
| 0,01 | 20 | 0,04 | 500 | 500 |

![Hai lời giải trên instance góc tường](figures/tv5/corner.png)
Hình 1. Instance góc tường với L = 10 m, ε = 0,1 m, hai khung cùng tỷ lệ. Trái: cover nhỏ nhất {A, C}, 2 ảnh, tour 20 m. Phải: lời giải gộp {B1, B2, B3}, 3 ảnh, tour 0,4 m.

### Khả năng hiện thực hình học

Bảng 1 được khai báo trong mã, không phải do ray casting sinh ra, nên cần kiểm tra rằng nó không mâu thuẫn với một camera thật. A có x < 0 nên nằm sau mặt phẳng của W2 và không thể thấy W2; C đối xứng. Năm tư thế này được đưa vào `geometry.visibility_matrix` với một camera chung (FOV ngang 82°, khoảng cách 0,5 đến 12 m, góc tới tối đa 80°), rồi quét FOV dọc từ 20° đến 59° theo bước 1°. Trong khoảng 33° đến 44°, vét cạn trên ma trận ray casting vẫn cho cover nhỏ nhất duy nhất {A, C} và lời giải gộp dài 0,4 m. Ở FOV dọc 40°, ma trận này chỉ khác bảng 1 ở chỗ B2 thấy thêm hai tam giác của dải 1, và hai lời giải không đổi. Ngoài khoảng trên, phản ví dụ mất hiệu lực với camera này. Định lý 1 vì vậy đúng cho quan hệ nhìn thấy đã khai báo và hiện thực được với một camera cụ thể, không phải với mọi camera.

## Distance-aware greedy

### Ý tưởng và mã giả

Greedy set cover chọn viewpoint thêm được nhiều diện tích mới nhất và bỏ qua vị trí. Hàm `distance_aware_greedy` giữ khung đó nhưng chia phần diện tích mới cho một chi phí có tính quãng bay phát sinh:

score(v) = gain(v) / (1 + λ · ins(v) / d̄)

Trong đó gain(v) là diện tích chưa phủ mà v nhìn thấy, ins(v) là chi phí chèn rẻ nhất của v vào tour hiện tại, và d̄ là trung bình các phần tử ngoài đường chéo của D. Phép chia cho d̄ làm λ không có thứ nguyên. Số 1 ở mẫu đóng vai trò chi phí cố định của một lần chụp, và λ quy định quãng bay thêm đắt đến mức nào so với một lần chụp. Khi λ = 0, thuật toán chọn viewpoint như greedy set cover; khi λ lớn, nó gần như xếp hạng theo diện tích mới trên mỗi mét bay thêm.

Thuật toán 1. Distance-aware greedy.

```text
DISTANCE-AWARE-GREEDY(Vis, a, τ, D, λ, start, polish):
  gain[v] ← Σ_{f ∈ Vis(v)} a_f với mọi v;  T ← ();  covered ← ∅
  d̄ ← trung bình ngoài đường chéo của D (lấy 1 nếu bằng 0)
  if có start: TAKE(start, 0)
  while diện tích của covered < ngưỡng:
    if |T| = 0: ins[v] ← 0
    else if |T| = 1: ins[v] ← 2 · D(T[0], v)
    else: ins[v] ← min trên các cạnh (x, y) của tour T: D(x, v) + D(v, y) − D(x, y)
    U ← {v chưa chọn : gain[v] > 0}
    if U = ∅: báo lỗi "không đạt được ngưỡng"
    v* ← argmax_{v ∈ U} gain[v] / (1 + λ · ins[v] / d̄)   (hòa: chỉ số nhỏ nhất)
    TAKE(v*, vị trí chèn rẻ nhất của v*)
  if polish: return 2-OPT(D, T)
  return T

TAKE(v, pos):
  N ← Vis(v) \ covered;  covered ← covered ∪ N
  for each f ∈ N, for each u nhìn thấy f: gain[u] ← gain[u] − a_f
  chèn v vào T tại vị trí pos
```

Ví dụ chạy tay trên instance góc tường với λ = 1, d̄ = 4,166 m. Ở bước 1 tour rỗng nên ins = 0 với mọi viewpoint; A và C có điểm 9, mỗi B có điểm 6, và thuật toán chọn A do chỉ số nhỏ hơn. Ở bước 2, C có gain 9, ins = 20 m và điểm 1,55, còn B2 có gain 3, ins = 10,42 m và điểm 0,86. C được chọn, kết quả là tour 20 m. Nếu tour được khởi tạo tại B1, B2 có gain 6, ins = 0,2 m và điểm 5,73, cao hơn 1,71 của A, và thuật toán đi tới lời giải 0,4 m.

Ví dụ này đồng thời cho thấy hạn chế chính của phương pháp: bước đầu tiên không có thông tin khoảng cách, nên distance-aware greedy không giải được chính phản ví dụ đã làm động cơ cho nó nếu không có điểm xuất phát gần góc nhà. Ở bước 2, score(C) / score(B_i) ≥ 3/2 với mọi λ ≥ 0, vì gain của C gấp ba gain của B_i và D(A, C) ≤ 2 · D(A, B_i) do tính đối xứng. Chạy trực tiếp với λ = 0; 1; 16 và 10⁶ đều cho tour 20 m; với start = B1 và λ = 16, kết quả là 0,4 m.

### Tính đúng đắn và đảm bảo

Hai bất biến được giữ ở đầu mỗi vòng lặp: gain[v] = c(T ∪ {v}) − c(T) với mọi v, và covered = Cov(T). Mỗi vòng thêm một viewpoint có gain dương và không chọn lại viewpoint cũ, nên có tối đa m vòng. Thuật toán dừng khi đạt ràng buộc phủ, hoặc báo lỗi khi không còn ứng viên có ích. Bước 2-opt chỉ đổi thứ tự nên không ảnh hưởng tới tính khả thi.

Khi λ = 0, τ = 100% và mọi tam giác có diện tích bằng nhau, thuật toán chọn viewpoint theo greedy của Chvátal (1979), nên cận |S| ≤ H(n) · k* ≤ (ln n + 1) · k* chứng minh ở phần TV2 vẫn đúng. Khi λ > 0, cận này không còn đúng nguyên dạng, vì chứng minh cần chi phí cố định cho từng tập, còn ở đây chi phí 1 + λ · ins(v) / d̄ thay đổi theo tour. Một cận yếu hơn vẫn còn. Do 0 ≤ ins(v) ≤ 2 · D_max khi D là metric, viewpoint được chọn có gain không nhỏ hơn 1/κ lần gain lớn nhất, với κ = 1 + 2λ · D_max / d̄ và D_max là phần tử lớn nhất của D. Một viewpoint nào đó của cover nhỏ nhất thấy ít nhất 1/k* phần chưa phủ, nên mỗi bước nhân phần chưa phủ với hệ số không quá 1 − 1/(κ · k*). Với τ = 100% và a_min là diện tích tam giác nhỏ nhất, suy ra:

số viewpoint |S| ≤ κ · k* · ln(A_cov / a_min) + 1

Cận này tăng tuyến tính theo λ và chỉ nói về số viewpoint. Không có đảm bảo nào cho độ dài tour: phản ví dụ ở phần trước cho thấy tỷ số so với OPT có thể lớn tùy ý với mọi λ.

Lazy evaluation bằng heap của TV2 không dùng được khi λ > 0. Kỹ thuật đó cần điểm số không bao giờ tăng, trong khi ins(v) có thể giảm mạnh khi một viewpoint gần v vừa vào tour. Khóa cũ trong heap khi đó không còn là cận trên của điểm thật, nên mã nguồn tính lại mọi điểm ở mỗi bước.

### Độ phức tạp

Khởi tạo gain là một phép nhân ma trận thưa với vector, tốn O(nnz). Mỗi tam giác chuyển sang đã phủ đúng một lần, nên tổng chi phí cập nhật gain là O(nnz), cộng O(m) mỗi bước cho phép trừ vector. Tính ins ở bước có |T| viewpoint tốn O(m · |T|), cộng dồn thành O(m · k²). Mỗi lượt 2-opt tốn O(k²). Với r là số lượt 2-opt, tổng thời gian là O(nnz + m · k² + r · k²). Bộ nhớ thêm, chưa kể D, là O(nnz + m · k + n) cho bản CSC của Vis, mảng chi phí chèn và cờ đã phủ.

Hàm trả về các bộ đếm iterations, gain_updates (số phần tử khác 0 của Vis đã chạm khi cập nhật), insertion_evals (số cặp ứng viên và cạnh đã đánh giá), two_opt_moves và two_opt_evals. Hai bộ đếm gain_updates và insertion_evals ứng trực tiếp với hai số hạng đầu của độ phức tạp.

## ACO cho bài toán gộp

### Biểu diễn và thuật toán

Nhóm cài MAX-MIN Ant System (MMAS; Stützle và Hoos, 2000) trong `extensions/aco.py`. ACO được chọn vì quá trình một con kiến đi từng bước tạo ra tập viewpoint và thứ tự bay cùng lúc.

Một lời giải là danh sách viewpoint theo thứ tự ghé thăm, có độ dài không cố định. Kiến bắt đầu với danh sách rỗng và chọn viewpoint đầu tiên với xác suất tỷ lệ với gain(v)^β. Từ viewpoint hiện tại u, kiến chuyển sang v với xác suất tỷ lệ với

ph[u, v]^α · η(v)^β, trong đó η(v) = gain(v) / (1 + D(u, v) / d̄)

trên các ứng viên chưa thăm có gain dương. Kiến dừng ngay khi đạt ràng buộc phủ. Mọi lời giải được dựng đều khả thi, nên không cần bước sửa lời giải hay hàm phạt. Hai toán tử cải thiện được áp dụng sau đó: bước tỉa duyệt lời giải theo thứ tự ngược và bỏ viewpoint nào mà phần còn lại vẫn đủ phủ, rồi 2-opt cải thiện thứ tự. Fitness là độ dài tour sau hai bước này.

Thuật toán 2. ACO cho bài toán gộp.

```text
ACO-JOINT(Vis, a, τ, D, n_ants, n_iter, α, β, ρ, seed):
  ph[u, v] ← 1 với mọi u, v;  best ← rỗng
  for it = 0, ..., n_iter − 1:
    for mỗi con kiến trong n_ants con:
      P ← CONSTRUCT(ph)
      if local_search: P ← 2-OPT(D, PRUNE(P))
      giữ lời giải ngắn nhất của vòng lặp là P_it
    if L(P_it) < L(best): best ← P_it
    if L(best) = 0: dừng
    P_dep ← best nếu it + 1 chia hết cho 5, ngược lại P_it
    ph ← (1 − ρ) · ph
    for each cạnh (u, v) của tour P_dep: cộng 1 / L(P_dep) vào ph[u, v] và ph[v, u]
    ph_max ← 1 / (ρ · L(best));  ph_min ← ph_max / (2m)
    if it = 0: ph[u, v] ← ph_max với mọi u, v
    cắt mọi ph[u, v] vào đoạn [ph_min, ph_max]
  return best

CONSTRUCT(ph):
  P ← ();  gain như Thuật toán 1
  while P chưa đạt ngưỡng phủ:
    chọn ngẫu nhiên v theo xác suất ở trên;  thêm v vào cuối P;  cập nhật gain
  return P

PRUNE(P):
  for each v trong P theo thứ tự ngược:
    if P \ {v} vẫn đạt ngưỡng phủ: bỏ v khỏi P
  return P
```

Bản cài đặt đơn giản hóa bài báo gốc ở cận dưới: ph_min = ph_max / (2m) thay cho công thức theo p_best. Do phép gán ở vòng lặp đầu tiên, lượng pheromone đặt trong vòng đó bị ghi đè.

### Tham số và ngân sách

Một lần đánh giá là một lời giải hoàn chỉnh đã qua dựng, tỉa và 2-opt. Thuật toán dừng sau n_iter vòng lặp hoặc khi tìm được tour dài 0; tham số time_limit có trong mã nhưng không dùng trong thực nghiệm. Ngân sách là 20 × 50 = 1.000 lần đánh giá.

Bảng 3. Tham số của các phương pháp gộp. λ, β, ρ, α được chọn lần lượt theo thứ tự này trên hoa_hakanaia, seed ứng viên 100–109, theo trung vị độ dài tour.

| Tham số | Khoảng đã thử | Giá trị chọn | Ý nghĩa |
| :---- | :---- | :---- | :---- |
| λ (distance-aware greedy) | 0; 0,25; 0,5; 1; 2; 4; 8; 16; 32; 64 | 1 | Trọng số quãng bay |
| β | 1; 2; 4 | 4 | Trọng số thông tin heuristic |
| ρ | 0,05; 0,1; 0,3 | 0,3 | Tốc độ bay hơi |
| α | 1; 2 | 2 | Trọng số pheromone |
| n_ants, n_iter | không dò | 20, 50 | Ngân sách 1.000 lần đánh giá |
| local_search | không dò | bật | Tỉa và 2-opt |

Ba giá trị β, ρ, α đều nằm ở biên trên của khoảng đã thử, nên có thể còn bộ tham số tốt hơn ngoài khoảng này. Nhóm không mở rộng khoảng sau khi đã xem kết quả trên các mesh báo cáo. Trên tập chỉnh tham số, trung vị độ dài tour của ACO là 99,1 [98,3; 102,9] m với bộ tham số được chọn; con số này là 107,3 [104,4; 109,4] m khi bỏ pheromone và 142,4 [135,5; 146,2] m khi tắt bước tỉa và 2-opt.

### Đảm bảo

ACO không có đảm bảo về chất lượng trong thời gian hữu hạn. Stützle và Dorigo (2002) chứng minh tính hội tụ cho một lớp thuật toán ACO gồm cả MMAS. Lập luận tương tự áp dụng cho bản cài đặt này: ph luôn nằm trong [ph_min, ph_max] với tỷ số cố định 2m. Khi D là metric, xét một lời giải tối ưu có ít viewpoint nhất; mỗi viewpoint của nó đều cần thiết nên có gain dương khi tới lượt, do đó mỗi con kiến dựng được lời giải này với xác suất không nhỏ hơn một hằng số dương. Xác suất đã tìm thấy lời giải tối ưu vì vậy tiến tới 1 khi số vòng lặp tăng, nhưng kết quả này không cho biết cần bao nhiêu vòng lặp. Bất biến hữu ích hơn trong thực hành là best luôn khả thi và L(best) không bao giờ tăng.

Trên instance góc tường, ACO với tham số mặc định của hàm tìm được lời giải 0,4 m ở cả 30 seed từ 0 đến 29. Nó thoát được bẫy của greedy vì viewpoint đầu tiên được chọn ngẫu nhiên: với β = 2, xác suất bắt đầu tại một viewpoint B là 3 · 6² / (2 · 9² + 3 · 6²) = 0,4.

### Độ phức tạp

Mỗi bước dựng tính trọng số cho mọi ứng viên, tốn O(m), và một con kiến chạm mỗi phần tử khác 0 của Vis tối đa một lần khi cập nhật gain. Dựng một lời giải tốn O(nnz + k · m), bước tỉa tốn O(Σ_{v ∈ P} |Vis(v)| + k²), và 2-opt tốn O(r · k²). Bay hơi và cắt pheromone tốn O(m²) mỗi vòng lặp. Một vòng lặp vì vậy tốn O(n_ants · (nnz + k · m + r · k²) + m²) thời gian. Bộ nhớ là O(m²) cho ma trận pheromone, cùng bậc với D. Các bộ đếm trả về gồm ants, iterations, steps, pruned, two_opt_moves và two_opt_evals.

## Thực nghiệm mở rộng

### Thiết lập

Thực nghiệm so sánh các phương pháp gộp với pipeline hai pha trên mesh thật. Mọi phương pháp nhận cùng tập ứng viên, cùng Vis và cùng D trên từng instance, với cùng ràng buộc c(S) ≥ 0,95 · A_cov.

* Mesh chỉnh tham số: hoa_hakanaia (225 tam giác), seed ứng viên 100–109.
* Mesh báo cáo: solarPlant (278 tam giác), BigBen (526) và mbs_3k (2.499), seed ứng viên 0–29. Hai tập mesh và hai tập seed đều rời nhau.
* Ứng viên: 150 viewpoint mỗi instance, kiểu normal; phần "Mật độ ứng viên của pipeline chung" lặp lại phép so sánh với 0,2 ứng viên/m². Camera có FOV 90° × 60°, khoảng cách 1–12 m, góc tới tối đa 60°.
* Khoảng cách: lưới voxel 2 m, inflate 0,4 m, có mặt đất; Dijkstra kèm làm trơn đường và metric closure. Đây là khoảng cách trên mô hình lưới, chưa phải đường bay đã kiểm tra an toàn liên tục.

Camera, voxel và các tệp mesh giống `configs/pipeline.yaml` của nhóm. Khác biệt là số ứng viên: nghiên cứu chính cố định 150, còn pipeline chung tăng số ứng viên theo diện tích bề mặt, nên độ dài tour ở hai mức không so trực tiếp được.

Bảy phương pháp được so sánh:

* greedy2p: greedy set cover (λ = 0), thứ tự theo phép chèn rẻ nhất, rồi 2-opt.
* ilp2opt: ILP cho cover nhỏ nhất, rồi nearest neighbour và 2-opt.
* ilp_lkh: cùng cover của ILP, rồi LKH với 10 lần chạy. LKH là heuristic, không chứng nhận tour tối ưu.
* ilp_restart: cùng cover của ILP, rồi 1.000 lần khởi tạo ngẫu nhiên kèm 2-opt, giữ tour ngắn nhất.
* dagreedy: distance-aware greedy với λ = 1, rồi 2-opt.
* aco: ACO cho bài toán gộp với tham số ở bảng 3.
* aco_nophero: như aco nhưng α = 0, dùng để tách riêng tác dụng của pheromone.

Về ngân sách, ilp_restart, aco và aco_nophero cùng được 1.000 lần đánh giá, mỗi lần là một lời giải đã qua 2-opt. Chi phí một lần đánh giá không bằng nhau, vì ACO còn phải dựng tập phủ, nên ACO tốn nhiều thời gian hơn. Bốn phương pháp còn lại (greedy2p, ilp2opt, ilp_lkh, dagreedy) chỉ chạy một lần với một seed cố định và dùng ít thời gian hơn nhiều; so sánh ACO với chúng không phải so sánh cùng ngân sách. So sánh cùng ngân sách là cặp aco và ilp_restart; cặp aco và ilp_lkh cho biết ACO có thắng một TSP solver mạnh trên cùng cover hay không.

Thời gian được đo khi sáu tiến trình chạy song song trên Apple M2 (8 nhân, 16 GB RAM), Python 3.14.3, NumPy 2.5.5, SciPy 1.18.1, nên chỉ có giá trị tham khảo. Thời gian và bộ nhớ trong các bảng lấy từ lần chạy ngày 22/12/2026 (commit ebafa4f cộng script nghiên cứu khi đó chưa commit). Lần chạy ngày 23/12/2026 từ commit 11adb00 thêm ilp_lkh và cho đúng cùng độ dài tour, số viewpoint và bộ đếm của sáu phương pháp cũ. Máy khi đó chịu tải nặng từ chương trình khác, nên chỉ thời gian của ilp_lkh (dấu *) lấy từ lần chạy này và có thể cao hơn thực tế. Lệnh chạy: `python -m extensions.real_study --config configs/tv5_real_study.json --workers 6`.

### So sánh trên 30 tập ứng viên

Bảng 4. Trung vị [Q1; Q3] trên 30 seed ứng viên. Coverage tính trên tổng diện tích mesh.

| Mesh | Phương pháp | Độ dài tour (m) | Số viewpoint | Coverage toàn mesh (%) | Thời gian (s) |
| :---- | :---- | ----: | ----: | ----: | ----: |
| solarPlant | greedy2p | 395,9 [382,8; 404,3] | 41,0 [39,2; 41,8] | 92,1 [91,4; 93,4] | 0,010 [0,008; 0,010] |
| solarPlant | ilp2opt | 378,9 [371,8; 395,3] | 38,0 [36,0; 39,0] | 92,4 [91,4; 93,4] | 0,100 [0,076; 0,213] |
| solarPlant | ilp_lkh | 372,3 [357,7; 380,6] | 38,0 [36,0; 39,0] | 92,4 [91,4; 93,4] | 0,22 [0,13; 0,34] * |
| solarPlant | dagreedy | 366,7 [356,4; 378,2] | 41,0 [39,0; 41,0] | 92,1 [91,4; 93,2] | 0,010 [0,008; 0,010] |
| solarPlant | ilp_restart | 372,3 [357,7; 380,6] | 38,0 [36,0; 39,0] | 92,4 [91,4; 93,4] | 3,5 [3,2; 3,9] |
| solarPlant | aco | 337,8 [331,0; 347,7] | 41,0 [39,0; 41,8] | 92,1 [91,1; 93,2] | 9,4 [8,8; 10,2] |
| solarPlant | aco_nophero | 362,1 [355,8; 372,1] | 42,0 [40,0; 43,0] | 92,1 [91,1; 93,2] | 12,3 [10,9; 13,1] |
| BigBen | greedy2p | 649,4 [638,6; 670,9] | 75,0 [73,0; 77,0] | 72,3 [71,2; 72,8] | 0,017 [0,017; 0,021] |
| BigBen | ilp2opt | 629,4 [614,4; 639,7] | 73,0 [71,2; 75,0] | 72,2 [71,2; 72,9] | 0,063 [0,046; 0,181] |
| BigBen | ilp_lkh | 595,4 [577,9; 604,4] | 73,0 [71,2; 75,0] | 72,2 [71,2; 72,9] | 0,33 [0,14; 0,52] * |
| BigBen | dagreedy | 639,6 [623,0; 659,6] | 75,0 [74,0; 77,0] | 72,3 [71,2; 72,9] | 0,020 [0,019; 0,021] |
| BigBen | ilp_restart | 607,0 [591,8; 616,1] | 73,0 [71,2; 75,0] | 72,2 [71,2; 72,9] | 8,2 [7,9; 8,7] |
| BigBen | aco | 582,1 [568,8; 595,3] | 75,0 [73,0; 77,0] | 72,2 [71,1; 72,9] | 20,4 [18,9; 21,3] |
| BigBen | aco_nophero | 611,2 [594,1; 623,3] | 76,0 [74,2; 78,8] | 72,2 [71,1; 72,8] | 22,7 [21,9; 24,4] |
| mbs_3k | greedy2p | 808,5 [775,3; 853,7] | 83,0 [80,2; 86,5] | 50,3 [49,0; 50,8] | 0,024 [0,021; 0,025] |
| mbs_3k | ilp2opt | 791,2 [765,5; 829,3] | 82,0 [80,0; 85,5] | 50,2 [49,0; 50,7] | 0,241 [0,176; 0,348] |
| mbs_3k | ilp_lkh | 760,1 [726,4; 797,5] | 82,0 [80,0; 85,5] | 50,2 [49,0; 50,7] | 0,55 [0,47; 0,85] * |
| mbs_3k | dagreedy | 795,8 [768,9; 829,3] | 83,0 [81,0; 87,5] | 50,2 [49,1; 50,8] | 0,024 [0,022; 0,028] |
| mbs_3k | ilp_restart | 766,5 [732,5; 811,0] | 82,0 [80,0; 85,5] | 50,2 [49,0; 50,7] | 10,3 [9,9; 10,7] |
| mbs_3k | aco | 733,4 [708,4; 761,0] | 84,0 [81,0; 87,2] | 50,2 [49,0; 50,7] | 21,9 [21,0; 22,9] |
| mbs_3k | aco_nophero | 758,5 [731,8; 789,7] | 85,0 [82,0; 87,8] | 50,2 [49,0; 50,7] | 25,5 [24,2; 26,5] |

ILP chứng nhận tối ưu ở cả 90 instance, và mọi lời giải đều đạt ràng buộc phủ. Coverage toàn mesh thấp trên BigBen và mbs_3k là do tập ứng viên: trung vị diện tích thấy được chỉ là 76,0% và 52,8% diện tích mesh, so với 96,8% trên solarPlant.

Kiểm định dùng Wilcoxon signed-rank hai phía (Wilcoxon, 1945), ghép cặp theo seed ứng viên, với hiệu chỉnh Holm (1979) trên cả 27 phép so sánh độ dài. Effect size là rank-biserial cho mẫu ghép cặp; −1 nghĩa là a ngắn hơn ở mọi cặp khác nhau.

Bảng 5. Kiểm định độ dài tour, n = 30 cặp mỗi dòng. Giá trị âm nghĩa là a ngắn hơn b.

| Mesh | So sánh (a so với b) | Trung vị a − b (m) | Chênh lệch tương đối (%) | Thắng/thua | Effect size | p (Holm) |
| :---- | :---- | ----: | ----: | ----: | ----: | ----: |
| solarPlant | dagreedy so với greedy2p | −25,88 | −6,6 [−8,8; −3,9] | 29/1 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | dagreedy so với ilp2opt | −16,72 | −4,4 [−7,3; −1,3] | 26/4 | −0,86 | 4,63 · 10⁻⁵ |
| solarPlant | dagreedy so với ilp_lkh | 0,18 | 0,0 [−3,2; 1,7] | 14/16 | −0,15 | 0,980 |
| solarPlant | aco so với ilp2opt | −43,21 | −11,0 [−14,2; −9,3] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với ilp_lkh | −28,38 | −7,6 [−11,4; −5,8] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với ilp_restart | −28,67 | −7,6 [−11,5; −5,8] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với dagreedy | −28,64 | −7,7 [−9,8; −5,0] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với aco_nophero | −23,60 | −6,4 [−7,6; −5,3] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco_nophero so với ilp_restart | −6,65 | −1,8 [−3,9; 0,2] | 21/9 | −0,54 | 0,033 |
| BigBen | dagreedy so với greedy2p | −14,05 | −2,2 [−3,8; −0,5] | 23/7 | −0,69 | 0,003 |
| BigBen | dagreedy so với ilp2opt | 11,82 | 2,0 [−0,1; 4,5] | 9/21 | 0,73 | 0,002 |
| BigBen | dagreedy so với ilp_lkh | 45,97 | 8,1 [5,9; 9,5] | 0/30 | 1,00 | 5,03 · 10⁻⁸ |
| BigBen | aco so với ilp2opt | −45,46 | −7,4 [−8,8; −5,3] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| BigBen | aco so với ilp_lkh | −12,31 | −2,0 [−3,3; −1,1] | 27/3 | −0,91 | 9,98 · 10⁻⁶ |
| BigBen | aco so với ilp_restart | −25,10 | −4,3 [−4,9; −2,8] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| BigBen | aco so với dagreedy | −57,44 | −8,4 [−11,3; −7,3] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| BigBen | aco so với aco_nophero | −27,79 | −4,5 [−5,5; −3,6] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| BigBen | aco_nophero so với ilp_restart | 6,24 | 1,1 [−0,6; 1,9] | 10/20 | 0,41 | 0,149 |
| mbs_3k | dagreedy so với greedy2p | −13,98 | −1,8 [−3,6; −0,5] | 23/7 | −0,74 | 0,002 |
| mbs_3k | dagreedy so với ilp2opt | −7,60 | −1,0 [−3,3; 2,7] | 16/14 | −0,06 | 0,980 |
| mbs_3k | dagreedy so với ilp_lkh | 34,87 | 4,5 [3,0; 6,6] | 1/29 | 0,98 | 1,43 · 10⁻⁷ |
| mbs_3k | aco so với ilp2opt | −64,99 | −8,2 [−10,2; −5,8] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco so với ilp_lkh | −24,96 | −3,3 [−3,9; −2,6] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco so với ilp_restart | −32,62 | −4,1 [−5,4; −3,5] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco so với dagreedy | −60,89 | −7,7 [−8,9; −6,6] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco so với aco_nophero | −26,30 | −3,4 [−4,1; −2,7] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco_nophero so với ilp_restart | −8,62 | −1,2 [−1,8; 0,1] | 22/8 | −0,61 | 0,014 |

![Phân bố độ dài tour của bảy phương pháp](figures/tv5/real_compare_box.png)
Hình 2. Phân bố độ dài tour trên 30 seed ứng viên của ba mesh báo cáo.

Với 150 ứng viên, ACO cho tour ngắn hơn ilp_restart ở cả 90 instance, với mức giảm trung vị 7,6% trên solarPlant, 4,3% trên BigBen và 4,1% trên mbs_3k. Để đổi lấy tour ngắn hơn, ACO dùng nhiều hơn cover nhỏ nhất 1 đến 2 viewpoint theo trung vị hiệu ghép cặp. ACO cũng ngắn hơn aco_nophero ở cả 90 instance, nên phần lợi này không chỉ đến từ việc lấy mẫu nhiều lời giải. Khi bỏ pheromone, lợi thế trước ilp_restart giảm mạnh: vẫn có ý nghĩa trên solarPlant và mbs_3k, nhưng không còn trên BigBen (p = 0,149).

LKH là đối thủ mạnh hơn. So với ilp_lkh, ACO ngắn hơn ở 30/30 instance trên solarPlant (trung vị 7,6%), 27/30 trên BigBen (2,0%) và 30/30 trên mbs_3k (3,3%), cả ba đều có ý nghĩa thống kê. Trên BigBen, khoảng một nửa lợi thế của ACO trước ilp_restart biến mất khi thay 2-opt bằng LKH. Các kết quả này chỉ đúng cho 150 ứng viên; ở mật độ cao hơn, kết luận trên mbs_3k đảo chiều (bảng 9 và 10).

Distance-aware greedy cho kết quả yếu hơn. Nó ngắn hơn greedy2p trên cả ba mesh, nhưng so với ilp2opt thì chỉ thắng rõ trên solarPlant. Trên BigBen, nó dài hơn ilp2opt một cách có ý nghĩa thống kê (trung vị 2,0%, thua 21/30 instance), còn trên mbs_3k không có bằng chứng về khác biệt (p = 0,980). So với ilp_lkh, nó không khác biệt rõ trên solarPlant và dài hơn trên BigBen và mbs_3k. Ưu điểm của nó là thời gian: trung vị không quá 0,03 s trên cả ba mesh.

### Instance cố định và hội tụ

Để tách độ biến thiên của thuật toán khỏi độ biến thiên của tập ứng viên, mỗi mesh được cố định ở seed ứng viên 0 và chạy 30 seed của thuật toán.

Bảng 6. Độ dài tour, trung vị [Q1; Q3] trên 30 seed thuật toán, và thời gian trung vị. Tiêu đề cột ghi số lần đánh giá.

| Mesh | ilp_lkh (m) | ilp_restart, 1.000 lần | aco, 400 lần | aco, 1.000 lần | aco_nophero, 1.000 lần |
| :---- | ----: | ----: | ----: | ----: | ----: |
| solarPlant | 355,8 | 355,8 [355,8; 355,8] m; 4,1 s | 343,8 [340,7; 345,6] m; 4,1 s | 336,6 [334,4; 339,1] m; 10,2 s | 358,9 [356,6; 360,8] m; 13,4 s |
| BigBen | 609,5 | 621,1 [619,2; 625,8] m; 5,9 s | 601,4 [596,9; 603,9] m; 6,1 s | 583,4 [580,2; 586,8] m; 14,5 s | 617,7 [613,8; 620,1] m; 16,0 s |
| mbs_3k | 723,3 | 725,7 [725,0; 725,8] m; 6,8 s | 715,4 [712,4; 717,2] m; 6,2 s | 709,8 [705,6; 712,7] m; 13,5 s | 734,2 [730,9; 735,7] m; 16,6 s |

Với cùng 1.000 lần đánh giá, ACO ngắn hơn ilp_restart và aco_nophero trên cả ba mesh (Mann-Whitney hai phía, hiệu chỉnh Holm trên 18 phép so sánh, p ≤ 4,69 · 10⁻¹⁰). Với 400 lần đánh giá, thời gian trung vị của ACO xấp xỉ ilp_restart, và ACO vẫn ngắn hơn trên cả ba mesh: 12,0 m trên solarPlant, 19,7 m trên BigBen và 10,3 m trên mbs_3k (cùng kiểm định, p ≤ 2,80 · 10⁻⁹). ACO với 1.000 lần đánh giá cũng ngắn hơn ilp_lkh trên cả ba mesh ở instance này (Wilcoxon một mẫu, p = 1,68 · 10⁻⁸). Với 200 lần đánh giá, trung vị của ACO còn dài hơn ilp_restart trên solarPlant và mbs_3k; với 100 lần thì dài hơn trên cả ba mesh.

![Đường hội tụ của ACO](figures/tv5/real_convergence.png)
Hình 3. Độ dài tốt nhất theo số lời giải đã đánh giá, trung vị và IQR trên 30 seed thuật toán. Đường đứt là kết quả cuối của ilp_restart. Trục hoành dùng thang log.

### Khoảng cách tới tối ưu

Với 14 ứng viên và ràng buộc c(S) ≥ 0,9 · A_cov, quy hoạch động theo tập con (Held và Karp, 1962) trong `exact_small` tính được chính xác cả tối ưu của bài toán gộp lẫn exact2p, tức L_2p: cover nhỏ nhất có tour ngắn nhất. Gap = 100 · (L / OPT − 1).

Bảng 7. Gap so với tối ưu của bài toán gộp, trung vị [Q1; Q3] trên 30 instance nhỏ mỗi mesh.

| Mesh | Phương pháp | Gap (%) | Gap lớn nhất (%) | Đạt tối ưu |
| :---- | :---- | ----: | ----: | ----: |
| solarPlant | exact2p | 0,00 [0,00; 2,27] | 20,23 | 20/30 |
| solarPlant | greedy2p | 9,46 [6,32; 19,56] | 33,29 | 1/30 |
| solarPlant | ilp2opt | 9,03 [5,57; 18,11] | 33,77 | 3/30 |
| solarPlant | ilp_lkh | 8,15 [4,18; 16,61] | 32,38 | 4/30 |
| solarPlant | dagreedy | 5,69 [1,07; 7,54] | 12,34 | 5/30 |
| solarPlant | ilp_restart | 8,15 [4,18; 16,61] | 32,38 | 4/30 |
| solarPlant | aco | 0,00 [0,00; 0,00] | 6,61 | 27/30 |
| solarPlant | aco_nophero | 0,00 [0,00; 0,00] | 0,16 | 29/30 |
| BigBen | exact2p | 0,57 [0,00; 3,59] | 11,47 | 13/30 |
| BigBen | greedy2p | 7,39 [3,86; 10,08] | 14,37 | 3/30 |
| BigBen | ilp2opt | 7,39 [4,06; 10,02] | 17,70 | 3/30 |
| BigBen | ilp_lkh | 6,52 [3,76; 8,97] | 14,37 | 3/30 |
| BigBen | dagreedy | 3,69 [0,29; 7,77] | 16,06 | 8/30 |
| BigBen | ilp_restart | 6,52 [3,76; 8,97] | 14,37 | 3/30 |
| BigBen | aco | 0,00 [0,00; 0,49] | 4,30 | 21/30 |
| BigBen | aco_nophero | 0,00 [0,00; 0,00] | 4,02 | 23/30 |
| mbs_3k | exact2p | 0,67 [0,00; 5,95] | 28,31 | 12/30 |
| mbs_3k | greedy2p | 7,67 [2,51; 12,12] | 28,56 | 3/30 |
| mbs_3k | ilp2opt | 8,83 [2,19; 13,96] | 36,96 | 3/30 |
| mbs_3k | ilp_lkh | 7,13 [2,19; 13,27] | 28,31 | 3/30 |
| mbs_3k | dagreedy | 3,43 [0,84; 9,25] | 31,00 | 6/30 |
| mbs_3k | ilp_restart | 7,13 [2,19; 13,27] | 28,31 | 3/30 |
| mbs_3k | aco | 0,00 [0,00; 0,14] | 5,18 | 22/30 |
| mbs_3k | aco_nophero | 0,00 [0,00; 0,15] | 4,65 | 21/30 |

Dòng exact2p đo riêng cái giá của việc tách pha. Ngay cả khi giải tối ưu cả hai pha, pipeline hai pha chỉ đạt tối ưu của bài toán gộp ở 45/90 instance, và gap lớn nhất là 28,31%. Tuy vậy gap trung vị không quá 0,67%: trên các instance này, tách pha thường mất ít, đôi khi mất nhiều. Phản ví dụ ở phần trước là trường hợp xấu nhất, không phải trường hợp điển hình. ACO đạt tối ưu ở 70/90 instance. Ở kích thước này, pheromone không cho lợi thế rõ: aco_nophero đạt tối ưu ở 73/90 instance. Bảng này không có kiểm định và không suy rộng được sang 150 ứng viên.

### Độ phức tạp thực nghiệm

Bảng 8. Tăng số ứng viên m trên hoa_hakanaia, seed ứng viên 0. Thời gian là trung vị của ba lần chạy, không có tiến trình song song; ACO chạy 2 vòng lặp.

| Phương pháp | m | nnz | Số viewpoint | Thời gian (ms) | Bộ nhớ đỉnh (MB) | Bộ đếm chính |
| :---- | ----: | ----: | ----: | ----: | ----: | :---- |
| dagreedy | 50 | 728 | 17 | 1,1 | 0,04 | insertion_evals 6.800; gain_updates 707 |
| dagreedy | 100 | 1.445 | 17 | 1,1 | 0,06 | insertion_evals 13.600; gain_updates 1.410 |
| dagreedy | 200 | 3.074 | 16 | 1,1 | 0,12 | insertion_evals 24.000; gain_updates 3.012 |
| dagreedy | 400 | 6.418 | 14 | 1,1 | 0,21 | insertion_evals 36.400; gain_updates 6.264 |
| dagreedy | 800 | 12.739 | 13 | 1,3 | 0,38 | insertion_evals 62.400; gain_updates 12.433 |
| aco | 50 | 728 | 18 | 57,7 | 0,04 | steps 769 |
| aco | 100 | 1.445 | 17 | 60,4 | 0,10 | steps 779 |
| aco | 200 | 3.074 | 17 | 59,6 | 0,35 | steps 763 |
| aco | 400 | 6.418 | 15 | 59,9 | 1,30 | steps 715 |
| aco | 800 | 12.739 | 15 | 68,6 | 5,03 | steps 727 |

![Thời gian theo số ứng viên](figures/tv5/real_scaling.png)
Hình 4. Thời gian chạy theo số ứng viên m, hai trục log.

Bộ đếm insertion_evals bằng đúng m · k(k − 1)/2 ở cả năm kích thước, khớp số hạng O(m · k²); độ dốc log-log theo m là 0,78 thay vì 1 vì số viewpoint k giảm từ 17 xuống 13. Bộ đếm gain_updates có độ dốc 1,04, khớp số hạng O(nnz). Bộ nhớ đỉnh của ACO có độ dốc 1,77, đang tiến gần bậc hai của ma trận pheromone. Ngược lại, thời gian gần như không đổi (độ dốc 0,03 và 0,05): các phép tính trên m phần tử được NumPy thực hiện theo mảng, nên ở m ≤ 800 thời gian có lẽ do chi phí cố định của mỗi bước quyết định. Phép đo thời gian này không xác nhận bậc tiệm cận; các bộ đếm mới làm điều đó.

### Mật độ ứng viên của pipeline chung

Phần này lặp lại phép so sánh trên 30 seed với mật độ 0,2 ứng viên/m² của `configs/pipeline.yaml`: 225 ứng viên trên solarPlant, 844 trên BigBen và 1.758 trên mbs_3k. Tham số, ngân sách và kiểm định giữ nguyên. Trung vị diện tích thấy được tăng lên 98,9%, 99,6% và 94,2% diện tích mesh, nên đây là các bài toán gần với việc kiểm tra trọn công trình hơn. ILP chứng nhận tối ưu ở cả 90 instance. Lệnh chạy: `python -m extensions.real_study --config configs/tv5_density_study.json --workers 6`, cần `LKH_BIN`; mã nguồn ở commit 11adb00, chạy ngày 23/12/2026.

Bảng 9. Trung vị [Q1; Q3] trên 30 seed ứng viên, mật độ 0,2 ứng viên/m².

| Mesh | Phương pháp | Độ dài tour (m) | Số viewpoint | Coverage toàn mesh (%) | Thời gian (s) |
| :---- | :---- | ----: | ----: | ----: | ----: |
| solarPlant | greedy2p | 388,9 [371,9; 407,1] | 39,0 [37,0; 40,8] | 94,6 [93,9; 95,3] | 0,01 [0,01; 0,01] |
| solarPlant | ilp2opt | 371,2 [354,3; 389,0] | 35,5 [35,0; 36,8] | 94,6 [94,2; 95,3] | 0,24 [0,19; 0,45] |
| solarPlant | ilp_lkh | 358,4 [345,4; 371,4] | 35,5 [35,0; 36,8] | 94,6 [94,2; 95,3] | 0,32 [0,23; 0,53] |
| solarPlant | dagreedy | 359,5 [349,7; 369,2] | 39,0 [38,0; 40,8] | 94,6 [93,9; 95,0] | 0,01 [0,01; 0,02] |
| solarPlant | ilp_restart | 358,4 [345,4; 371,4] | 35,5 [35,0; 36,8] | 94,6 [94,2; 95,3] | 4,29 [3,54; 4,81] |
| solarPlant | aco | 316,8 [309,1; 335,6] | 39,0 [38,0; 40,0] | 94,2 [93,9; 95,0] | 11,28 [10,89; 12,01] |
| solarPlant | aco_nophero | 354,4 [345,5; 366,1] | 41,0 [40,0; 42,8] | 94,2 [93,9; 95,0] | 12,98 [11,48; 14,66] |
| BigBen | greedy2p | 706,4 [676,0; 716,1] | 80,0 [77,2; 81,0] | 94,7 [94,6; 94,9] | 0,03 [0,03; 0,04] |
| BigBen | ilp2opt | 653,0 [634,5; 665,1] | 73,0 [72,0; 74,0] | 94,6 [94,4; 94,8] | 2,07 [1,50; 2,66] |
| BigBen | ilp_lkh | 618,9 [606,5; 628,2] | 73,0 [72,0; 74,0] | 94,6 [94,4; 94,8] | 2,30 [1,73; 2,69] |
| BigBen | dagreedy | 655,9 [636,6; 671,7] | 80,5 [79,0; 82,0] | 94,7 [94,5; 94,9] | 0,04 [0,03; 0,04] |
| BigBen | ilp_restart | 633,2 [620,9; 642,3] | 73,0 [72,0; 74,0] | 94,6 [94,4; 94,8] | 9,74 [9,13; 10,80] |
| BigBen | aco | 601,9 [589,8; 620,2] | 80,0 [78,2; 82,0] | 94,6 [94,5; 94,8] | 25,74 [25,11; 27,43] |
| BigBen | aco_nophero | 693,0 [687,0; 697,3] | 90,5 [88,0; 92,8] | 94,6 [94,4; 94,8] | 29,88 [28,69; 35,24] |
| mbs_3k | greedy2p | 1142,0 [1118,7; 1170,7] | 150,0 [148,2; 154,0] | 89,5 [89,3; 89,9] | 0,13 [0,13; 0,15] |
| mbs_3k | ilp2opt | 1080,3 [1066,0; 1096,7] | 139,0 [137,0; 141,8] | 89,6 [89,3; 90,0] | 3,55 [3,15; 4,79] |
| mbs_3k | ilp_lkh | 1039,7 [1020,9; 1047,7] | 139,0 [137,0; 141,8] | 89,6 [89,3; 90,0] | 4,22 [3,72; 5,37] |
| mbs_3k | dagreedy | 1097,1 [1087,3; 1122,7] | 152,5 [151,0; 155,8] | 89,6 [89,3; 90,0] | 0,13 [0,12; 0,14] |
| mbs_3k | ilp_restart | 1062,4 [1049,5; 1075,4] | 139,0 [137,0; 141,8] | 89,6 [89,3; 90,0] | 18,53 [17,39; 19,61] |
| mbs_3k | aco | 1056,1 [1039,2; 1070,2] | 159,5 [156,0; 163,0] | 89,5 [89,3; 89,9] | 49,89 [47,39; 55,06] |
| mbs_3k | aco_nophero | 1147,9 [1137,3; 1162,5] | 176,5 [172,0; 178,8] | 89,5 [89,3; 89,9] | 59,04 [55,65; 63,37] |

Bảng 10. Kiểm định độ dài tour ở mật độ 0,2, n = 30 cặp mỗi dòng, Wilcoxon signed-rank với hiệu chỉnh Holm trên 27 phép so sánh.

| Mesh | So sánh (a so với b) | Trung vị a − b (m) | Chênh lệch tương đối (%) | Thắng/thua | Effect size | p (Holm) |
| :---- | :---- | ----: | ----: | ----: | ----: | ----: |
| solarPlant | dagreedy so với greedy2p | −29,08 | −7,4 [−10,4; −4,5] | 29/1 | −0,98 | 2,42 · 10⁻⁷ |
| solarPlant | dagreedy so với ilp2opt | −13,05 | −3,7 [−5,7; −0,7] | 23/7 | −0,74 | 0,001 |
| solarPlant | dagreedy so với ilp_lkh | 3,01 | 0,8 [−1,7; 1,7] | 10/20 | 0,22 | 0,594 |
| solarPlant | aco so với ilp2opt | −52,30 | −14,2 [−15,1; −11,5] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với ilp_lkh | −38,18 | −10,5 [−12,0; −9,5] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với ilp_restart | −38,18 | −10,5 [−12,0; −9,5] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với dagreedy | −38,52 | −10,7 [−12,5; −9,2] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco so với aco_nophero | −35,84 | −10,0 [−11,4; −9,2] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| solarPlant | aco_nophero so với ilp_restart | −1,59 | −0,4 [−1,8; 0,9] | 16/14 | −0,27 | 0,594 |
| BigBen | dagreedy so với greedy2p | −44,63 | −6,3 [−9,3; −4,4] | 28/2 | −0,97 | 5,12 · 10⁻⁷ |
| BigBen | dagreedy so với ilp2opt | 5,11 | 0,8 [−1,7; 3,8] | 14/16 | 0,23 | 0,594 |
| BigBen | dagreedy so với ilp_lkh | 36,53 | 6,0 [3,1; 9,4] | 1/29 | 1,00 | 5,59 · 10⁻⁸ |
| BigBen | aco so với ilp2opt | −41,73 | −6,4 [−8,6; −4,7] | 29/1 | −1,00 | 5,59 · 10⁻⁸ |
| BigBen | aco so với ilp_lkh | −13,13 | −2,1 [−3,2; 0,3] | 20/10 | −0,70 | 0,003 |
| BigBen | aco so với ilp_restart | −25,16 | −4,0 [−5,3; −2,1] | 28/2 | −0,97 | 4,25 · 10⁻⁷ |
| BigBen | aco so với dagreedy | −49,41 | −7,5 [−10,1; −4,5] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| BigBen | aco so với aco_nophero | −86,82 | −12,3 [−14,0; −10,7] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| BigBen | aco_nophero so với ilp_restart | 59,59 | 9,6 [8,6; 11,2] | 0/30 | 1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | dagreedy so với greedy2p | −38,38 | −3,4 [−4,9; −2,2] | 28/2 | −0,94 | 1,64 · 10⁻⁶ |
| mbs_3k | dagreedy so với ilp2opt | 15,47 | 1,4 [−0,1; 3,6] | 9/21 | 0,66 | 0,005 |
| mbs_3k | dagreedy so với ilp_lkh | 64,70 | 6,3 [4,7; 7,2] | 0/30 | 1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco so với ilp2opt | −30,93 | −2,8 [−3,7; −0,9] | 24/6 | −0,87 | 3,41 · 10⁻⁵ |
| mbs_3k | aco so với ilp_lkh | 18,07 | 1,8 [0,8; 3,0] | 4/26 | 0,84 | 8,49 · 10⁻⁵ |
| mbs_3k | aco so với ilp_restart | −4,37 | −0,4 [−1,7; 0,4] | 19/11 | −0,38 | 0,293 |
| mbs_3k | aco so với dagreedy | −47,17 | −4,3 [−5,5; −2,9] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco so với aco_nophero | −90,68 | −8,0 [−8,7; −7,2] | 30/0 | −1,00 | 5,03 · 10⁻⁸ |
| mbs_3k | aco_nophero so với ilp_restart | 84,95 | 8,1 [7,3; 9,3] | 0/30 | 1,00 | 5,03 · 10⁻⁸ |

![Phân bố độ dài tour ở mật độ 0,2](figures/tv5/density_compare_box.png)
Hình 5. Phân bố độ dài tour trên 30 seed ứng viên, mật độ 0,2 ứng viên/m².

Kết quả phụ thuộc vào mesh:

* solarPlant: ACO ngắn hơn ilp_lkh ở 30/30 instance, trung vị 10,5%.
* BigBen: ACO ngắn hơn ilp_lkh ở 20/30 instance, trung vị 2,1% (p = 0,003). Lợi thế nhỏ và không ổn định.
* mbs_3k: ACO dài hơn ilp_lkh ở 26/30 instance, trung vị 1,8% (p = 8,49 · 10⁻⁵), và không khác biệt rõ với ilp_restart (p = 0,293).

ACO cũng dùng nhiều viewpoint hơn cover nhỏ nhất: trung vị hiệu ghép cặp là 3 trên solarPlant, 7 trên BigBen và 20 trên mbs_3k. Thời gian trung vị của ACO gấp khoảng 36, 11 và 12 lần ilp_lkh trên ba mesh này. Pheromone vẫn có ích: aco ngắn hơn aco_nophero ở cả 90 instance. Một cách giải thích là 1.000 lần đánh giá không đủ khi số ứng viên tăng từ 150 lên 1.758, nhưng nghiên cứu này không kiểm tra giả thuyết đó.

Vì vậy nhóm không kết luận rằng ACO luôn tốt hơn pipeline hai pha. Trong các cấu hình đã thử, ACO có lợi rõ trên solarPlant, có lợi nhỏ trên BigBen, và thua ILP + LKH trên mbs_3k khi số ứng viên lớn.

### Hạn chế

* ILP trả về một cover nhỏ nhất bất kỳ, không phải cover nhỏ nhất có tour ngắn nhất. Trên các instance nhỏ, ilp_restart và ilp_lkh vì vậy có gap lớn hơn exact2p dù cùng số viewpoint, và một phần lợi thế của ACO có thể đến từ việc chọn cover này chứ không phải từ việc dùng thêm viewpoint.
* Tham số của ACO được chọn với 150 ứng viên trên hoa_hakanaia và giữ nguyên ở mật độ 0,2, cùng ngân sách 1.000 lần đánh giá. Kết quả trên mbs_3k vì vậy không cho biết ACO sẽ ra sao nếu được chỉnh lại hoặc chạy lâu hơn.
* Chỉ có ba mesh báo cáo và một mesh chỉnh tham số. Kết luận không suy rộng sang công trình khác.
* aco_nophero dùng lại β và ρ đã chọn cho ACO, không được chỉnh riêng, nên phép so sánh này có thể thiên vị ACO.
* Mục tiêu chỉ có độ dài bay. Nếu mỗi lần chụp tốn thời gian đáng kể, việc ACO dùng thêm viewpoint sẽ làm giảm lợi ích.
* 150 ứng viên không đủ để thấy toàn bộ BigBen và mbs_3k, nên các tour ở nghiên cứu chính chỉ phủ một phần công trình. Mật độ 0,2 khắc phục phần lớn điều này.

## Related work

### FC-Planner

Feng và cộng sự (2024) lập đường bay phủ cho công trình 3D phức tạp dựa trên skeleton. Phương pháp tính các điểm ROSA (generalized rotational symmetry axis) từ đám mây điểm, làm trơn chúng thành một đồ thị skeleton, rồi tách đồ thị thành các nhánh có hướng ít thay đổi. Đám mây điểm được phân về từng nhánh, tạo thành các không gian con. Viewpoint năm bậc tự do được sinh dọc các tia xuất phát từ skeleton, sau đó một mô hình cập nhật kiểu hấp dẫn gộp viewpoint phủ ít vào viewpoint phủ nhiều để giảm số lượng. Phần định tuyến có hai tầng: tầng toàn cục giải một TSP bất đối xứng trên các không gian con bằng LKH, tầng cục bộ tìm đường qua các viewpoint trong từng không gian con một cách song song, rồi các chỗ nối được tinh chỉnh theo kiểu 2-opt. Theo Bảng I của bài báo, trên cảnh Marina Bay Sands phương pháp đạt coverage 94,0% với 185 viewpoint và đường bay 1396,2 m; tác giả báo cáo thời gian tính nhanh hơn 10 lần so với các phương pháp được so sánh. Đây là số liệu của tác giả. Nhóm không chạy lại, và cấu hình camera khác với cấu hình trong phần thực nghiệm nên không so sánh trực tiếp được.

Đặt vào khung bài toán gộp, FC-Planner vẫn giảm số viewpoint trước và định tuyến sau. Điểm khác với pipeline hai pha của nhóm là phân rã theo không gian: skeleton chia bài toán thành các phần nhỏ, nhờ đó viewpoint trong một phần nằm gần nhau và tour được ghép theo từng phần. Cách này giới hạn quãng bay lãng phí bằng cấu trúc hình học thay vì đưa khoảng cách vào tiêu chí chọn viewpoint.

### Lấy mẫu lại viewpoint

Bircher và cộng sự (2016) luân phiên hai bước: tìm một tập viewpoint mới vẫn phủ toàn bộ nhưng có chi phí đường đi thấp hơn, và tính lại đường nối chúng. Khoảng cách vì vậy ảnh hưởng tới vị trí viewpoint qua từng vòng lặp. Theo phần TV3, mỗi tam giác được gán một viewpoint, nên số ảnh cố định theo mesh; các phương pháp ở đây ngược lại được chọn cả số lượng viewpoint. Đoạn này dựa trên tóm tắt của bài báo và mô tả ở phần TV3, chưa đối chiếu với toàn văn; chi tiết bước lấy mẫu lại nằm ở phần TV3.

### Lập kế hoạch dựa trên lấy mẫu

Englot và Hover (2013) lập kế hoạch phủ ba chiều cho robot kiểm tra thân tàu dưới nước. Theo tóm tắt, bài báo đề xuất một phương pháp dựa trên lấy mẫu, gồm thuật toán lập kế hoạch, thuật toán làm trơn đường đi và phân tích tính đầy đủ theo xác suất. Nhóm chưa đọc toàn văn nên không so sánh chi tiết với bài này.

### TSPN và generalized TSP

Các kết quả về xấp xỉ đã nêu ở phần đầu (Arkin và Hassin, 1994; Dumitrescu và Mitchell, 2003; Safra và Schwartz, 2006). Bài toán gộp với τ = 100% có thể đưa về generalized TSP bằng cách nhân bản viewpoint cho từng tam giác mà nó thấy. Noon và Bean (1993) biến đổi generalized TSP thành TSP bất đối xứng, còn GLNS (Smith và Imeson, 2017) là một heuristic mạnh chuyên cho generalized TSP. Nhóm chưa chạy GLNS; đây là baseline đáng thêm nhất nếu mở rộng nghiên cứu.

Bảng 11. So sánh cách kết hợp coverage và định tuyến của các hướng.

| Hướng | Cách kết hợp coverage và tour | Số viewpoint | Đảm bảo về độ dài tour |
| :---- | :---- | :---- | :---- |
| Pipeline hai pha của nhóm | Không: set cover xong mới giải TSP | Nhỏ nhất (ILP) hoặc gần nhỏ nhất (greedy) | Không so với OPT (Định lý 1) |
| Bircher và cộng sự (2016) | Luân phiên: lấy mẫu lại viewpoint theo tour hiện tại | Một viewpoint mỗi tam giác (theo phần TV3) | Không nêu trong phần đã đọc |
| FC-Planner (2024) | Phân rã theo skeleton, định tuyến hai tầng | Giảm bằng mô hình hấp dẫn trước khi định tuyến | Không nêu trong phần đã đọc |
| Thuật toán xấp xỉ TSPN | Gộp hoàn toàn, vị trí liên tục | Không phải đối tượng tối ưu | Hằng số cho một số lớp miền trong mặt phẳng |
| Distance-aware greedy (nhóm) | Quãng bay chèn thêm nằm trong điểm chọn viewpoint | Tự do | Không |
| ACO (nhóm) | Một lời giải gồm cả tập viewpoint và thứ tự | Tự do | Không trong thời gian hữu hạn |

## Animation

Animation do `viz/animate.py` sinh ra. Mỗi khung hình đặt các lời giải cạnh nhau trong các hệ trục 3D cùng giới hạn. Tam giác chưa thấy có màu xám nhạt, đã phủ có màu xanh lá, và các tam giác thuộc ảnh vừa chụp có màu cam. Vòng tròn rỗng là viewpoint chưa ghé, vòng tròn đặc là viewpoint đã ghé, mũi tên đen là hướng camera, chấm đỏ là UAV và đường màu là quãng đã bay. Góc trên của mỗi khung ghi coverage theo tổng diện tích, số mét đã bay và số ảnh đã chụp. Mọi UAV bay cùng tốc độ, nên lời giải ngắn hơn kết thúc sớm hơn và đứng yên ở trạng thái cuối. Mặc định mỗi animation dài 12 giây ở 15 khung hình mỗi giây.

Bảng 12. Các animation và lệnh sinh.

| Animation | Nội dung | Lệnh | Kết quả |
| :---- | :---- | :---- | :---- |
| Góc tường | Hai pha và gộp trên instance góc tường | `python -m viz` | `results/tv5/viz/corner.gif` |
| Mesh thật | `ilp2opt`, `dagreedy` và `aco` trên solarPlant, seed ứng viên 0 | `python -m extensions.real_study --animate solarPlant` | `results/tv5_real/solarPlant_joint.gif` |
| Pipeline của nhóm | Bốn pipeline hai pha trên BigBen | `make demo-viz` | `results/pipeline_demo/viz/BigBen.gif` |

Animation mesh thật phát lại đúng các lời giải mà thực nghiệm ở phần trước đã lưu trong `plans_seed0.json`, nên cần chạy nghiên cứu trước. Đường bay vòng qua công trình được dựng lại bằng A* và string pulling (`viz/pipeline_demo.py`); vì ma trận D dùng Dijkstra, đường được vẽ có thể dài hơi khác giá trị trong D.

![Khung cuối của animation solarPlant](figures/tv5/solarPlant_joint.png)
Hình 6. Khung hình cuối của animation trên solarPlant, seed ứng viên 0. Từ trái sang phải: ilp2opt, dagreedy, aco. Quãng bay ghi trên hình là độ dài đường dựng lại, có thể lệch nhẹ so với D.

### Lời thoại đề xuất cho video

> *(corner.gif)* Đây là một góc nhà với hai bức tường. Bên trái, pipeline hai pha chọn ít ảnh nhất: hai ảnh, mỗi ảnh chụp trọn một tường. Nhưng hai vị trí này cách nhau mười mét, nên UAV phải bay hai mươi mét. Bên phải, lời giải gộp dùng ba ảnh đứng sát góc nhà và chỉ bay bốn mươi xăng-ti-mét. Dùng nhiều ảnh hơn mà đường bay ngắn hơn năm mươi lần. Khi ba vị trí này tiến lại gần nhau, tỷ số đó tăng không giới hạn.
>
> *(solarPlant_joint.gif)* Còn đây là mesh nhà máy điện mặt trời thật. Ba UAV bay cùng tốc độ. Phần chuyển sang màu xanh là bề mặt đã được chụp, màu cam là ảnh vừa chụp. Bên trái là pipeline hai pha: 37 ảnh, khoảng 377 mét. Ở giữa, distance-aware greedy: 41 ảnh, 346 mét. Bên phải, ACO: 40 ảnh, khoảng 336 mét. Chụp thêm vài ảnh, nhưng bay ngắn hơn.

## Tài liệu tham khảo của phần này

* Arkin, E. M., & Hassin, R. (1994). Approximation algorithms for the geometric covering salesman problem. *Discrete Applied Mathematics*, 55(3), 197–218. doi:10.1016/0166-218X(94)90008-6
* Bircher, A., Kamel, M., Alexis, K., Burri, M., Oettershagen, P., Omari, S., Mantel, T., & Siegwart, R. (2016). Three-dimensional coverage path planning via viewpoint resampling and tour optimization for aerial robots. *Autonomous Robots*, 40, 1059–1078. doi:10.1007/s10514-015-9517-1
* Chvátal, V. (1979). A greedy heuristic for the set-covering problem. *Mathematics of Operations Research*, 4(3), 233–235. doi:10.1287/moor.4.3.233
* Current, J. R., & Schilling, D. A. (1989). The covering salesman problem. *Transportation Science*, 23(3), 208–213. doi:10.1287/trsc.23.3.208
* Dinur, I., & Steurer, D. (2014). Analytical approach to parallel repetition. *STOC 2014*, 624–633. doi:10.1145/2591796.2591884
* Dumitrescu, A., & Mitchell, J. S. B. (2003). Approximation algorithms for TSP with neighborhoods in the plane. *Journal of Algorithms*, 48(1), 135–159. arXiv:1703.01640
* Englot, B., & Hover, F. S. (2013). Three-dimensional coverage planning for an underwater inspection robot. *The International Journal of Robotics Research*, 32(9–10), 1048–1073. doi:10.1177/0278364913490046
* Feng, C., Li, H., Zhang, M., Chen, X., Zhou, B., & Shen, S. (2024). FC-Planner: A skeleton-guided planning framework for fast aerial coverage of complex 3D scenes. *IEEE ICRA 2024*. doi:10.1109/ICRA57147.2024.10610621, arXiv:2309.13882
* Held, M., & Karp, R. M. (1962). A dynamic programming approach to sequencing problems. *Journal of the Society for Industrial and Applied Mathematics*, 10(1), 196–210. doi:10.1137/0110015
* Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6(2), 65–70. JSTOR 4615733
* Noon, C. E., & Bean, J. C. (1993). An efficient transformation of the generalized traveling salesman problem. *INFOR*, 31(1), 39–44. doi:10.1080/03155986.1993.11732212
* Papadimitriou, C. H. (1977). The Euclidean travelling salesman problem is NP-complete. *Theoretical Computer Science*, 4(3), 237–244. doi:10.1016/0304-3975(77)90012-3
* Safra, S., & Schwartz, O. (2006). On the complexity of approximating TSP with neighborhoods and related problems. *Computational Complexity*, 14(4), 281–307. doi:10.1007/s00037-005-0200-3
* Smith, S. L., & Imeson, F. (2017). GLNS: An effective large neighborhood search heuristic for the generalized traveling salesman problem. *Computers & Operations Research*, 87, 1–19. doi:10.1016/j.cor.2017.05.010
* Stützle, T., & Dorigo, M. (2002). A short convergence proof for a class of ant colony optimization algorithms. *IEEE Transactions on Evolutionary Computation*, 6(4), 358–365. doi:10.1109/TEVC.2002.802444
* Stützle, T., & Hoos, H. H. (2000). MAX-MIN Ant System. *Future Generation Computer Systems*, 16(8), 889–914. doi:10.1016/S0167-739X(00)00043-1
* Wilcoxon, F. (1945). Individual comparisons by ranking methods. *Biometrics Bulletin*, 1, 80–83. Bản in lại: doi:10.1007/978-1-4612-4380-9_16
